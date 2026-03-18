#!/usr/bin/env python3
"""
Generate workflow SVG diagrams and validate text placement.

Usage:
    generate_pipeline_diagrams.py [options] <spec_json>...

Arguments:
    <spec_json>  Diagram specification JSON file to render.

Options:
    -f --fail-on-overlap  Exit non-zero if any overlap remains.
    -v --verbose          Enable verbose logging.
    -q --quiet            Suppress log output.
    -V --version          Show the script version and exit.
    -h --help             Show this help message and exit.
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
from dataclasses import dataclass
from typing import Any

from docopt import docopt
from loguru import logger


VERSION = "0.1.0"
LABEL_FONT_SIZE = 18
SUB_FONT_SIZE = 13
LABEL_LINE_HEIGHT = 22
SUB_LINE_HEIGHT = 18
TEXT_BLOCK_PADDING = 4
TRACK_CLEARANCE = 16
STATION_CLEARANCE = 10
TEXT_MARGIN = 8
LABEL_WIDTH_FACTOR = 0.58
SUB_WIDTH_FACTOR = 0.53
RIGHT_BOUNDARY_PADDING = 24
BOTTOM_BOUNDARY_PADDING = 16
DEFAULT_CANDIDATE_SHIFTS = [0, -30, 30, -60, 60]


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


@dataclass(frozen=True)
class Rect:
    x0: float
    y0: float
    x1: float
    y1: float

    @property
    def width(self) -> float:
        return self.x1 - self.x0

    @property
    def height(self) -> float:
        return self.y1 - self.y0

    def intersects(self, other: "Rect") -> bool:
        return not (
            self.x1 <= other.x0
            or self.x0 >= other.x1
            or self.y1 <= other.y0
            or self.y0 >= other.y1
        )

    def shifted(self, dx: float, dy: float) -> "Rect":
        return Rect(
            self.x0 + dx,
            self.y0 + dy,
            self.x1 + dx,
            self.y1 + dy,
        )


@dataclass(frozen=True)
class TextPlacement:
    station_id: str
    position: str
    shift: float
    anchor_x: float
    label_x: float
    label_y: float
    subtitle_positions: list[tuple[float, float, str]]
    rect: Rect
    score: float
    collisions: list[str]


def load_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def resolve_path(base: pathlib.Path, value: str) -> pathlib.Path:
    path = pathlib.Path(value)
    if path.is_absolute():
        return path
    return (base / path).resolve()


def text_width(text: str, font_size: int, factor: float) -> float:
    return len(text) * font_size * factor


def text_block_size(label: str, subtitles: list[str]) -> tuple[float, float]:
    widths = [text_width(label, LABEL_FONT_SIZE, LABEL_WIDTH_FACTOR)]
    widths.extend(
        text_width(line, SUB_FONT_SIZE, SUB_WIDTH_FACTOR)
        for line in subtitles
    )
    width = max(widths) + (2 * TEXT_BLOCK_PADDING)
    height = LABEL_LINE_HEIGHT + (
        len(subtitles) * SUB_LINE_HEIGHT
    ) + (2 * TEXT_BLOCK_PADDING)
    return width, height


def rect_for_anchor(
    anchor_x: float,
    align: str,
    block_width: float,
    top_y: float,
    block_height: float,
) -> Rect:
    if align == "middle":
        x0 = anchor_x - (block_width / 2.0)
    elif align == "end":
        x0 = anchor_x - block_width
    else:
        x0 = anchor_x
    return Rect(x0, top_y, x0 + block_width, top_y + block_height)


def track_rectangles(spec: dict[str, Any]) -> list[tuple[str, Rect]]:
    rectangles: list[tuple[str, Rect]] = []
    for track in spec["tracks"]:
        width = float(track.get("stroke_width", 18)) / 2.0
        width += TRACK_CLEARANCE
        points = track["points"]
        for idx in range(len(points) - 1):
            x1, y1 = points[idx]
            x2, y2 = points[idx + 1]
            if y1 == y2:
                rectangles.append(
                    (
                        track["id"],
                        Rect(min(x1, x2), y1 - width, max(x1, x2), y1 + width),
                    )
                )
            elif x1 == x2:
                rectangles.append(
                    (
                        track["id"],
                        Rect(x1 - width, min(y1, y2), x1 + width, max(y1, y2)),
                    )
                )
            else:
                raise SystemExit(
                    "Only orthogonal track segments are supported."
                )
    return rectangles


def circle_intersects_rect(
    center_x: float,
    center_y: float,
    radius: float,
    rect: Rect,
) -> bool:
    closest_x = min(max(center_x, rect.x0), rect.x1)
    closest_y = min(max(center_y, rect.y0), rect.y1)
    dx = center_x - closest_x
    dy = center_y - closest_y
    return (dx * dx) + (dy * dy) < (radius * radius)


def station_objects(spec: dict[str, Any]) -> list[dict[str, Any]]:
    return spec["stations"]


def candidate_positions(station: dict[str, Any]) -> list[str]:
    preferred = station.get("preferred_position", "above")
    if preferred == "below":
        return ["below", "above"]
    return ["above", "below"]


def station_align(station: dict[str, Any]) -> str:
    return station.get("align", "start")


def candidate_shifts(station: dict[str, Any]) -> list[float]:
    shifts = station.get("candidate_shifts")
    if shifts is None:
        return DEFAULT_CANDIDATE_SHIFTS
    return [float(value) for value in shifts]


def block_top_y(
    station: dict[str, Any],
    block_height: float,
    position: str,
) -> float:
    cy = float(station["cy"])
    radius = float(station.get("radius", 18))
    clearance = float(station.get("text_clearance", 18))
    if position == "above":
        return cy - radius - clearance - block_height
    return cy + radius + clearance


def score_candidate(
    rect: Rect,
    track_rects: list[tuple[str, Rect]],
    stations: list[dict[str, Any]],
    placed_rects: list[tuple[str, Rect]],
    spec: dict[str, Any],
    station_id: str,
    position_rank: int,
    shift_value: float,
) -> tuple[float, list[str]]:
    collisions: list[str] = []
    score = position_rank * 1000.0
    score += abs(shift_value) * 3.0

    canvas_width = float(spec["canvas"]["width"])
    canvas_height = float(spec["canvas"]["height"])
    if rect.x0 < 0:
        overflow = abs(rect.x0)
        score += 100000.0 + (overflow * 100.0)
        collisions.append("left_boundary")
    if rect.x1 > canvas_width - RIGHT_BOUNDARY_PADDING:
        overflow = rect.x1 - (canvas_width - RIGHT_BOUNDARY_PADDING)
        score += 100000.0 + (overflow * 100.0)
        collisions.append("right_boundary")
    if rect.y0 < 0:
        overflow = abs(rect.y0)
        score += 100000.0 + (overflow * 100.0)
        collisions.append("top_boundary")
    if rect.y1 > canvas_height - BOTTOM_BOUNDARY_PADDING:
        overflow = rect.y1 - (canvas_height - BOTTOM_BOUNDARY_PADDING)
        score += 100000.0 + (overflow * 100.0)
        collisions.append("bottom_boundary")

    for track_id, track_rect in track_rects:
        if rect.intersects(track_rect):
            score += 100000.0
            collisions.append(f"track:{track_id}")

    for placed_station_id, placed_rect in placed_rects:
        if rect.intersects(placed_rect):
            score += 50000.0
            collisions.append(f"text:{placed_station_id}")

    for station in stations:
        radius = float(station.get("radius", 18)) + STATION_CLEARANCE
        if circle_intersects_rect(
            float(station["cx"]),
            float(station["cy"]),
            radius,
            rect,
        ):
            score += 80000.0
            collisions.append(f"station:{station['id']}")

    if collisions:
        logger.info(
            f"Candidate for `{station_id}` rejected with collisions: "
            f"{', '.join(collisions)}."
        )
    return score, collisions


def place_station_text(
    station: dict[str, Any],
    stations: list[dict[str, Any]],
    track_rects: list[tuple[str, Rect]],
    placed_rects: list[tuple[str, Rect]],
    spec: dict[str, Any],
) -> TextPlacement:
    label = str(station["label"])
    subtitles = [str(value) for value in station.get("subtitles", [])]
    block_width, block_height = text_block_size(label, subtitles)
    anchor_x = float(station.get("anchor_x", station["cx"]))
    align = station_align(station)

    best: TextPlacement | None = None
    for position_rank, position in enumerate(candidate_positions(station)):
        top_y = block_top_y(station, block_height, position)
        for shift_value in candidate_shifts(station):
            rect = rect_for_anchor(
                anchor_x + shift_value,
                align,
                block_width,
                top_y,
                block_height,
            )
            score, collisions = score_candidate(
                rect=rect,
                track_rects=track_rects,
                stations=stations,
                placed_rects=placed_rects,
                spec=spec,
                station_id=station["id"],
                position_rank=position_rank,
                shift_value=shift_value,
            )
            if align == "middle":
                label_anchor = rect.x0 + (block_width / 2.0)
            elif align == "end":
                label_anchor = rect.x1 - TEXT_BLOCK_PADDING
            else:
                label_anchor = rect.x0 + TEXT_BLOCK_PADDING

            label_y = rect.y0 + TEXT_BLOCK_PADDING + LABEL_FONT_SIZE
            subtitle_positions: list[tuple[float, float, str]] = []
            for idx, line in enumerate(subtitles):
                subtitle_y = label_y + (
                    (idx + 1) * SUB_LINE_HEIGHT
                )
                subtitle_positions.append((label_anchor, subtitle_y, line))

            placement = TextPlacement(
                station_id=str(station["id"]),
                position=position,
                shift=shift_value,
                anchor_x=anchor_x + shift_value,
                label_x=label_anchor,
                label_y=label_y,
                subtitle_positions=subtitle_positions,
                rect=rect,
                score=score,
                collisions=collisions,
            )
            if best is None or placement.score < best.score:
                best = placement

    if best is None:
        raise SystemExit(f"No placement candidates available for {station['id']}.")
    return best


def placement_sort_key(station: dict[str, Any]) -> tuple[float, float]:
    subtitles = [str(value) for value in station.get("subtitles", [])]
    width, _ = text_block_size(str(station["label"]), subtitles)
    priority = float(station.get("priority", 100))
    return (priority, -width)


def path_from_points(points: list[list[float]]) -> str:
    commands = [f"M{points[0][0]} {points[0][1]}"]
    commands.extend(f"L{point[0]} {point[1]}" for point in points[1:])
    return " ".join(commands)


def svg_styles() -> str:
    return """
      .bg { fill: #fbfaf5; }
      .track {
        fill: none;
        stroke-linecap: round;
        stroke-linejoin: round;
        stroke-width: 18;
      }
      .track-main { stroke: #165c7d; }
      .track-side { stroke: #c7483c; }
      .track-ref { stroke: #2c8a5a; }
      .station { fill: #fffdf7; stroke: #1f2933; stroke-width: 4; }
      .junction { fill: #fffdf7; stroke: #1f2933; stroke-width: 4; }
      .label {
        fill: #1f2933;
        font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif;
        font-size: 18px;
        font-weight: 700;
      }
      .sub {
        fill: #465362;
        font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif;
        font-size: 13px;
      }
      .tag {
        fill: #165c7d;
        font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif;
        font-size: 12px;
        font-weight: 700;
        letter-spacing: 0.08em;
        text-transform: uppercase;
      }
    """.strip("\n")


def render_svg(
    spec: dict[str, Any],
    placements: list[TextPlacement],
) -> str:
    canvas = spec["canvas"]
    lines: list[str] = [
        (
            '<svg xmlns="http://www.w3.org/2000/svg" '
            f'viewBox="0 0 {canvas["width"]} {canvas["height"]}" '
            'role="img" aria-labelledby="title desc">'
        ),
        f'  <title id="title">{spec["title"]}</title>',
        f'  <desc id="desc">{spec["desc"]}</desc>',
        "  <defs>",
        "    <style>",
        "\n".join(f"      {line}" for line in svg_styles().splitlines()),
        "    </style>",
        "  </defs>",
        (
            f'  <rect class="bg" width="{canvas["width"]}" '
            f'height="{canvas["height"]}" rx="{canvas.get("rx", 24)}"/>'
        ),
    ]

    for track in spec["tracks"]:
        lines.append(
            f'  <path class="track {track["class"]}" '
            f'd="{path_from_points(track["points"])}"/>'
        )

    for station in spec["stations"]:
        class_name = station.get("class", "station")
        lines.append(
            f'  <circle class="{class_name}" cx="{station["cx"]}" '
            f'cy="{station["cy"]}" r="{station.get("radius", 18)}"/>'
        )

    tag = spec["tag"]
    lines.append(
        f'  <text class="tag" x="{tag["x"]}" y="{tag["y"]}">{tag["text"]}</text>'
    )

    station_lookup = {
        placement.station_id: placement for placement in placements
    }
    for station in spec["stations"]:
        placement = station_lookup[station["id"]]
        align = station_align(station)
        lines.append(
            f'  <text class="label" text-anchor="{align}" '
            f'x="{placement.label_x}" y="{placement.label_y}">'
            f'{station["label"]}</text>'
        )
        for subtitle_x, subtitle_y, subtitle_text in placement.subtitle_positions:
            lines.append(
                f'  <text class="sub" text-anchor="{align}" '
                f'x="{subtitle_x}" y="{subtitle_y}">{subtitle_text}</text>'
            )

    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def final_overlap_check(
    placements: list[TextPlacement],
    stations: list[dict[str, Any]],
    track_rects: list[tuple[str, Rect]],
) -> list[dict[str, Any]]:
    issues: list[dict[str, Any]] = []
    for placement in placements:
        for track_id, track_rect in track_rects:
            if placement.rect.intersects(track_rect):
                issues.append(
                    {
                        "station_id": placement.station_id,
                        "type": "track_overlap",
                        "target": track_id,
                    }
                )
        for station in stations:
            radius = float(station.get("radius", 18)) + STATION_CLEARANCE
            if circle_intersects_rect(
                float(station["cx"]),
                float(station["cy"]),
                radius,
                placement.rect,
            ):
                issues.append(
                    {
                        "station_id": placement.station_id,
                        "type": "station_overlap",
                        "target": station["id"],
                    }
                )
        for other in placements:
            if other.station_id == placement.station_id:
                continue
            if placement.rect.intersects(other.rect):
                issues.append(
                    {
                        "station_id": placement.station_id,
                        "type": "text_overlap",
                        "target": other.station_id,
                    }
                )
    return issues


def generate_diagram(spec_path: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path, int]:
    spec = load_json(spec_path)
    stations = station_objects(spec)
    track_rects = track_rectangles(spec)
    sorted_stations = sorted(stations, key=placement_sort_key)

    placed_rects: list[tuple[str, Rect]] = []
    placements: list[TextPlacement] = []
    for station in sorted_stations:
        placement = place_station_text(
            station=station,
            stations=stations,
            track_rects=track_rects,
            placed_rects=placed_rects,
            spec=spec,
        )
        placements.append(placement)
        placed_rects.append((placement.station_id, placement.rect))

    issues = final_overlap_check(placements, stations, track_rects)
    output_svg = resolve_path(spec_path.parent, spec["output_svg"])
    output_report = resolve_path(spec_path.parent, spec["output_report"])
    output_svg.write_text(render_svg(spec, placements), encoding="utf-8")

    report_payload = {
        "spec": spec_path.name,
        "status": "ok" if not issues else "warning",
        "issue_count": len(issues),
        "issues": issues,
        "placements": [
            {
                "station_id": placement.station_id,
                "position": placement.position,
                "shift": placement.shift,
                "score": placement.score,
                "rect": {
                    "x0": placement.rect.x0,
                    "y0": placement.rect.y0,
                    "x1": placement.rect.x1,
                    "y1": placement.rect.y1,
                },
            }
            for placement in placements
        ],
    }
    output_report.write_text(
        json.dumps(report_payload, indent=2) + "\n",
        encoding="utf-8",
    )
    logger.info(
        f"Generated `{output_svg.name}` with {len(issues)} remaining issues."
    )
    return output_svg, output_report, len(issues)


if __name__ == "__main__":
    arguments = docopt(__doc__, version=VERSION)
    verbose = bool(arguments["--verbose"])
    quiet = bool(arguments["--quiet"])
    fail_on_overlap = bool(arguments["--fail-on-overlap"])
    set_logger(verbose, quiet)

    spec_paths = [
        pathlib.Path(path_str).resolve()
        for path_str in arguments["<spec_json>"]
    ]
    total_issues = 0
    for spec_path in spec_paths:
        _, _, issue_count = generate_diagram(spec_path)
        total_issues += issue_count

    if fail_on_overlap and total_issues:
        raise SystemExit(1)
