#!/usr/bin/env python3
"""Read-only October snapshot and paper-input audit for round 91.

Uses only the Python standard library. No network, no Lean compiler. Textual
anchors and dependency counts are checks, not mathematical verification.
"""
from __future__ import annotations
import argparse
import hashlib
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
TREE = "OpenAI-YM-20261028-3456e5e75cf8d4cd558955a5c7638fba2d68f464"
LOCK = "7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329"
R = "PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP"
J = "PhysicalNext/V9_JOINT_ENDPOINT_LOAD"
A = "AnalyticBridge/VERIFIED_RESET_STEP"

# Range is inclusive and refers to the unmodified original file.
ANCHORS = """
Independent/ConstructionRun 14-31 constructionRun|fundedRun|.choose|R2I.Funded
Gauge/MatrixGroup 18-35 Gauge
Gauge/Lie 178-182 Simple|≠ 0|I = ⊥
Gauge/Colors 41-76 lieDim|colorIso|colorScale|trace_color
Gauge/Colors 160-185 curvature|slopeConstant|24 * Real.pi
Gauge/Casimir 162-190 slopeConstant_pos
Gauge/Curvature 53-85 curvature
Wilson/Law 25-90 bare|partition
Lattice/Scale 28-129 period|denominator|scale|block
Lattice/Path 84-92 square
Lattice/Path 180-202 Agrees|LocalOn
Lattice/Support 43-81 cover
RG/History 44-161 stepSlow|Gentle|monotoneL|fitsPatch
RG/History 165-254 Running|Selected|path_shared|Transfer|starts|running
RG/Block 32-79 likelihood|prediction|frameMass|predictorMass|penaltyZ|density|push
RG/Block 123-205 chosen|noise_mass|isKernel
RG/Patch 29-59 radius|KernelChoices
RG/Patch 102-185 frame_unique|predictor_unique|frameMass|usesMin|eligible
RG/PathActions 138-188 metric_zero|loop_jets|kink|rows
RG/PathActions 210-244 clipped|principal|inChannels|cubic
RG/Activities 26-144 inventory
RG/Masks 27-174 Healthy|dirBound
RG/Push 25-57 push
R2I/Campaign/Accepted 40-85 engage|Funded|Poetry|hasSky|selectRun
R2I/Campaign/Bardo 24-24 theorem plentiful|Nonempty (Rolls M.p)|∀ (P:Rolls M.p)|Paid W' a|AsDivisors a.S|B.a=a
R2I/Campaign/Clock 55-108 allFactor|plentiful|Wait.engine|loadBoth|hYT.ready
OPE/Therm/Request 12-36 Offstage|Poetry|poetry_delay
FullVolume/Cross 26-57 makes|family
Source/Construction 35-52 wilson
FullVolume/Fares/Oz 18-43 Sky|fee
FullVolume/Roll/Fiscal 16-31 bountyV
PhysicalNext/UNMASKED_THROUGH_LAUNCH/Merchant 26-46 raise
Price/Intent 26-90 Sheet|Large|Rolls|eventually_large
Price/Intent 111-171 Paid|paysHigher|volume
Price/Length 41-128 Bar.bill|Bar.enters|Bar.allocated|Wait.lead
$R/Pane/Divisors 20-136 AsDivisors|Wait.engine|deepExp|Paid
Push/PRICE_COMPILER/Basic 20-36 StepStages
$R/Trio/Reps 20-28 maxFixed|tent|Meadow.studio
$R/Meadow/Reframe 44-54 studio
$R/Meadow/Mantel 70-81 roomSize
$R/Deck/Roused 38-47 width
$R/Roof/Income 18-31 agenda|halo|range|pipes|peak|jewels
$R/Opera 35-35 Treble|betaEntry
$R/Roof/Gates 61-61 Pew|first
$R/Census/Coffer 60-60 Tenement|betaEntry
$R/Height/Hip 33-37 Rich|betaEntry
$R/Pane/Calls 45-45 Planks|betaEntry
$R/Boulevard/Dawn 50-50 Pollened|betaEntry
$R/Yearling/Headwind 34-34 Acre|betaEntry
$R/Pane/Thrills 25-25 Paintings.Supply|sights|allowance
$J/Heir/Fusion 56-62 base|toll
Planned/ATOM_REGULAR_ESTIMATE/Geometry 47-54 toll
Org/Input 37-77 Alloy|prices : Priced delay|B : Directed|Stock.consumes
Overlay/Schedule 90-130 Priced|betaEntry|scaleEntry|consumes|Tendsto|paysHigher
Overlay/Prior 15-18 Tabs|grows|cheap
Vac/Treasury 111-113 fiat|paths|Real.log s/2
Next/SCHEDULE/Post 72-74 Boost.priced|Stock.Priced|hx.2
Push/PRICE_COMPILER/Post 43-45 DelayLe.prices|Stock.Priced|he.2
Further/PHYSICAL_PERIOD_LIMIT_F933/Timetable 210-226 Stock.raises|h₄.2
PCalc/Band 23-86 Directed|Program|begins|advances
PREC/Stacks 119-139 Horizon|Suffices|towers|crossings
PCalc/Loop 90-121 Planned|links|loopCap|retains
Pressure/Seeds 136-166 query|Ringing
AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/IssuePlan 83-103 Purchase
$R/Rent 20-99 Targets|Expenses|Register|Receiving
$R/Roost/Foundry 26-59 Factor|glazing|Use.from_menu|Use.supplier|worksNow|R.machine.prices
$R/Rain/Glazing 18-170 glazing
$R/Roof/Honey 20-100 WorksIn|volumic
$R/Roof/Porch 43-54 Autumn|sizes|shells|growth
$R/Venue 41-51 Touring|machine|hearing|sustains|starts|full|income
$J/Psalm/Madrigal 35-50 Cadence
$J/Heir/Hiring 40-70 Earlier|Offers
$J/Calendar 70-122 Funded|s.first ≤ i
$J/Folio/Season 50-69 Secured
$J/Psalm/Stage 14-26 Listens
$J/Psalm/Wages 61-78 Sustained
$A/Inherited 18-36 Pre
$A/Downstream 37-90 Machine|prices|PricedReset
UVNext/COUPLING_RESET/Prices 66-69 PricedReset|Sensor|allowance|threshold
SectorNext/GAUSSIAN_SECTOR_CHANGE/Handoff 88-99 Cosmos
FullVolume/Gain/Motion 45-88 Lead|Clever
FullVolume/Rise/Yes 43-83 Purch|Credit
FullVolume/Rise/Lemon 18-35 plenty
Extra/WILSON_STARTUP/Cake 38-60 Allows
Planned/RECIPE_STARTUP_PORT/Layout 37-53 AtTop
PhysicalNext/SERVICE/Mixer 34-48 origins
Shoot/Criteria 58-110 Relays|Issues
""".strip().replace("$R", R).replace("$J", J).replace("$A", A)

ROOTS = (R + "/Roost/Foundry", R + "/Rain/Glazing", A + "/Downstream",
         "PhysicalNext/SERVICE/Mixer", "UVNext/COUPLING_RESET/Prices")


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_manifest(path, prefix, restricted=False):
    n = 0
    for row in path.read_text().splitlines():
        sha, name = row.split("  ", 1)
        file = prefix / name
        if restricted:
            need(file.resolve().is_relative_to(prefix.resolve()), name)
        need(file.is_file() and digest(file) == sha, f"sha256 mismatch {name}")
        n += 1
    return n


def check_snapshot(root):
    lock = root / "SOURCES.sha256"
    need(digest(lock) == LOCK, "unexpected October source manifest")
    total = verify_manifest(lock, root, restricted=True)
    original = list((root / "YM").rglob("*.lean"))
    need((total, len(original)) == (9507, 9457), "unexpected snapshot size")
    print(f"verified {total} original files, including {len(original)} modules under YM")
    selected = {}
    errors = []
    for anchor in ANCHORS.splitlines():
        name, where, words = anchor.split(maxsplit=2)
        file = root / "YM" / (name + ".lean")
        if not file.is_file():
            errors.append(str(file))
            continue
        selected[name] = file
        a, b = (int(x) for x in where.split("-"))
        body = "\n".join(file.read_text().splitlines()[a-1:b])
        for word in words.split("|"):
            if word not in body:
                errors.append(f"{name} {where} missing {word!r}")
    need(not errors, "\n".join(errors))
    print(f"verified {len(ANCHORS.splitlines())} ranges in {len(selected)} selected files")
    return selected


def check_dependency_closure(root):
    imports = re.compile(r"^\s*(?:public\s+)?import\s+YM\.([\w.]+)", re.M)
    work = list(ROOTS)
    seen, alloys = set(), {}
    while work:
        name = work.pop()
        if name in seen:
            continue
        seen.add(name)
        file = root / "YM" / (name + ".lean")
        body = file.read_text()
        work.extend(x.replace(".", "/") for x in imports.findall(body))
        if re.search(r"\bAlloy\b", body):
            alloys[name] = body
    repeat = sorted(f for f in alloys if f.startswith(R + "/"))
    need((len(seen), len(alloys), len(repeat)) == (3238, 34, 20),
         "unexpected local import closure")
    fields, price_reads = set(), []
    for name, body in sorted(alloys.items()):
        ids = set(re.findall(r"\b(\w+)\s*:\s*(?:Org\.)?Alloy\b", body))
        for binder in ids:
            for line_no, line in enumerate(body.splitlines(), 1):
                for field in re.findall(r"\b" + re.escape(binder) + r"\.(\w+)", line):
                    if name in repeat:
                        fields.add(field)
                    if field == "prices":
                        price_reads.append((name, line_no))
    need(price_reads == [("Org/Input", 76)], f"price reads {price_reads}")
    need(fields == {"delay", "post", "B", "allowance", "sights"}, str(fields))
    print(f"lexical import closure {len(seen)}, Alloy text {len(alloys)}, Repeat subset {len(repeat)}")
    print("candidate .prices reads on names typed Alloy", price_reads)
    print("Repeat lexical fields incl. shadowed names", sorted(fields))
    return repeat


def check_links():
    referenced = set()
    refs = re.compile(r"\]\(([^)\s]+\.md)(?:#[^)]*)?\)")
    for src in HERE.glob("*.md"):
        for ref in refs.findall(src.read_text()):
            dst = (HERE / ref).resolve()
            need(dst.is_file(), f"broken link {src.name} -> {ref}")
            if dst.parent != HERE:
                referenced.add(dst)
    return referenced


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?",
                        default=Path("/tmp/ym-column-october-audit") / TREE)
    parser.add_argument("--list-inputs", action="store_true",
                        help="print selected original and paper hashes, without updating files")
    args = parser.parse_args()
    root = args.root.resolve()
    selected = check_snapshot(root)
    repeat = check_dependency_closure(root)
    sources = sorted({*selected.values(), *(root / "YM" / (n + ".lean") for n in repeat)})
    papers = check_links()
    import os
    if args.list_inputs:
        for src in sources:
            print(digest(src), src.relative_to(root), sep="  ")
        for src in sorted(papers):
            print(digest(src), os.path.relpath(src, HERE), sep="  ")
        return
    nsrc = verify_manifest(HERE / "sources.sha256", root, restricted=True)
    npaper = verify_manifest(HERE / "paper.sha256", HERE)
    listed_sources = {(root / row.split("  ", 1)[1]).resolve()
                      for row in (HERE / "sources.sha256").read_text().splitlines()}
    need(nsrc == len(sources) and listed_sources == set(sources),
         "selected source list mismatch")
    refs = {p.resolve() for p in papers}
    listed = { (HERE / row.split("  ", 1)[1]).resolve()
               for row in (HERE / "paper.sha256").read_text().splitlines() }
    need(refs == listed, "paper manifest and markdown links differ")
    print(f"verified {nsrc} primary-source and {npaper} cited paper digests")
    print("PASS  No Lean file was modified or compiled.")


if __name__ == "__main__":
    run()
