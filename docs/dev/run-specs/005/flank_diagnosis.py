#!/usr/bin/env python3
"""Say why a flank does or does not lie once in its own assembly.

    python flank_diagnosis.py PLACES.tsv OWN.sam OUT_PREFIX

``PLACES.tsv`` is a places table of ``docs/dev/truth-sets/locus_alleles.py`` and
``OWN.sam`` the alignments of its flanks to the assembly they were taken from
(``minimap2 -a --eqx -x asm20 -s 100 -P``). It needs Python 3.10, and it loads
``locus_alleles.py`` from this checkout, so that the rules are the same code and not a
copy of it.

``locus_alleles.py`` judges a place in another assembly only when each of its two
flanks lies exactly once in its own assembly, where it was taken from. In run 004 most
places failed that, and the table said ``not_unique`` or ``not_placed`` and no more.
This script looks at every flank with the same thresholds and says which rule it met.
It changes no state and no threshold.

``OUT_PREFIX.flanks.tsv`` has one line per flank that was written. ``outcome`` is the
first of these that fits:

``no_alignment``
    The aligner wrote no alignment of the flank at all.
``own_place_not_among_the_alignments``
    It wrote alignments, and none lies where the flank was taken from.
``own_alignment_too_short``, ``own_alignment_identity_low``, ``own_alignment_clipped``
    The alignment at the flank's own place has fewer than ``--min-placed`` bases, an
    identity under ``--min-identity``, or leaves out more than ``--max-inner-clip``
    bases at the end toward the place.
``several_full_placements``
    More than one alignment meets all three, so the flank lies in full at several
    places. ``full_placements`` says how many.
``a_second_copy_of_part_of_the_flank``
    One alignment meets all three, and another one at ``--rival-identity`` or more
    covers ``--rival-share`` of the same flank bases.
``placed_once``
    None of the above. The flank can be used.

The other columns give the numbers: the alignments of the flank, the full placements,
the rivals, the own alignment's bases, identity, and clip toward the place, and the
best other alignment by aligned bases with its place and identity. ``locus_outcome`` is
what ``locus_alleles.py`` itself says for the flank, and ``at_home`` whether its one
placement is the flank's own place. A flank is usable when the outcome is ``placed`` and
``at_home`` is ``yes``, which is the same as ``placed_once`` here. The script stops with
an error if the two ever differ.

``OUT_PREFIX.flanks.json`` counts the flanks by outcome, the places by the outcomes of
their two flanks, and the flanks by the number of full placements.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

LOCUS = Path(__file__).resolve().parents[2] / "truth-sets" / "locus_alleles.py"


def load_locus():
    spec = importlib.util.spec_from_file_location("locus_alleles", LOCUS)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def count_class(count: int) -> str:
    for limit, name in ((0, "0"), (1, "1"), (2, "2"), (10, "3-10"), (100, "11-100")):
        if count <= limit:
            return name
    return "101+"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("places")
    parser.add_argument("own_sam")
    parser.add_argument("prefix")
    parser.add_argument("--min-placed", type=int, default=200)
    parser.add_argument("--max-inner-clip", type=int, default=20)
    parser.add_argument("--min-identity", type=float, default=0.9)
    parser.add_argument("--rival-share", type=float, default=0.5)
    parser.add_argument("--rival-identity", type=float, default=0.8)
    options = parser.parse_args()
    locus = load_locus()
    places = locus.read_table(options.places, set(locus.PLACE_COLUMNS))
    hits = locus.read_hits(options.own_sam)
    names = {f"{place['place_id']}|{side}" for place in places for side in ("left", "right")}
    strangers = sorted(set(hits) - names)
    if strangers:
        raise SystemExit(
            f"{options.own_sam} holds {strangers[0]}, which is no flank of these places"
        )
    columns = (
        "place_id",
        "side",
        "set_aside",
        "outcome",
        "locus_outcome",
        "at_home",
        "alignments",
        "full_placements",
        "rivals",
        "own_aligned",
        "own_identity",
        "own_clip_toward_place",
        "best_other_place",
        "best_other_aligned",
        "best_other_identity",
    )
    by_outcome: Counter = Counter()
    by_place: Counter = Counter()
    by_full: Counter = Counter()
    not_written: Counter = Counter()
    with open(f"{options.prefix}.flanks.tsv", "w") as out:
        out.write("\t".join(columns) + "\n")
        for place in places:
            pair = []
            for side in ("left", "right"):
                if place[f"{side}_flank"] != "ok":
                    not_written[place[f"{side}_flank"]] += 1
                    pair.append(f"not_written_{place[f'{side}_flank']}")
                    continue
                found = hits.get(f"{place['place_id']}|{side}", [])
                toward = "left_out_after" if side == "left" else "left_out_before"
                first, last = int(place[f"{side}_flank_start"]), int(place[f"{side}_flank_end"])
                home = [
                    hit
                    for hit in found
                    if hit["contig"] == place["contig"]
                    and hit["strand"] == "+"
                    and hit["start"] <= last
                    and hit["end"] >= first
                ]

                def full(hit: dict, toward: str = toward) -> bool:
                    return (
                        hit["aligned"] >= options.min_placed
                        and hit["identity"] >= options.min_identity
                        and hit[toward] <= options.max_inner_clip
                    )

                # the alignment at the flank's own place: one that meets all three rules
                # if there is one, and otherwise the longest
                own = max(home, key=lambda hit: (full(hit), hit["aligned"]), default=None)
                good = [hit for hit in found if full(hit)]
                rivals = []
                if len(good) == 1:
                    (one,) = good
                    width = one["flank_end"] - one["flank_start"] + 1
                    for hit in found:
                        shared = min(one["flank_end"], hit["flank_end"]) - max(
                            one["flank_start"], hit["flank_start"]
                        )
                        if (
                            hit is not one
                            and hit["identity"] >= options.rival_identity
                            and shared + 1 >= options.rival_share * width
                        ):
                            rivals.append(hit)
                if not found:
                    outcome = "no_alignment"
                elif own is None:
                    outcome = "own_place_not_among_the_alignments"
                elif own["aligned"] < options.min_placed:
                    outcome = "own_alignment_too_short"
                elif own["identity"] < options.min_identity:
                    outcome = "own_alignment_identity_low"
                elif own[toward] > options.max_inner_clip:
                    outcome = "own_alignment_clipped"
                elif len(good) > 1:
                    outcome = "several_full_placements"
                elif rivals:
                    outcome = "a_second_copy_of_part_of_the_flank"
                else:
                    outcome = "placed_once"
                said, hit = locus.placement(found, side, options)
                at_home = hit is not None and any(hit is one for one in home)
                if (outcome == "placed_once") != (said == "placed" and at_home):
                    raise SystemExit(
                        f"{place['place_id']} {side}: {outcome} here and {said} in "
                        "locus_alleles.py. The two must agree."
                    )
                others = [hit for hit in found if hit is not own]
                other = max(others, key=lambda hit: hit["aligned"], default=None)
                values = (
                    place["place_id"],
                    side,
                    place["set_aside"],
                    outcome,
                    said,
                    "yes" if at_home else "no",
                    len(found),
                    len(good),
                    len(rivals),
                    own["aligned"] if own else ".",
                    f"{own['identity']:.4f}" if own else ".",
                    own[toward] if own else ".",
                    f"{other['contig']}:{other['start']}-{other['end']}:{other['strand']}"
                    if other
                    else ".",
                    other["aligned"] if other else ".",
                    f"{other['identity']:.4f}" if other else ".",
                )
                out.write("\t".join(map(str, values)) + "\n")
                by_outcome[outcome] += 1
                by_full[count_class(len(good))] += 1
                pair.append(outcome)
            usable = all(outcome == "placed_once" for outcome in pair)
            by_place["both_flanks_placed_once" if usable else " and ".join(sorted(set(pair)))] += 1
    summary = {
        "places": len(places),
        "flanks_written": sum(by_outcome.values()),
        "flanks_not_written": dict(sorted(not_written.items())),
        "flanks_by_outcome": dict(sorted(by_outcome.items())),
        "flanks_by_full_placements": dict(sorted(by_full.items())),
        "places_by_the_outcomes_of_their_flanks": dict(sorted(by_place.items())),
        "settings": {
            name: getattr(options, name)
            for name in (
                "min_placed",
                "max_inner_clip",
                "min_identity",
                "rival_share",
                "rival_identity",
            )
        },
    }
    with open(f"{options.prefix}.flanks.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
