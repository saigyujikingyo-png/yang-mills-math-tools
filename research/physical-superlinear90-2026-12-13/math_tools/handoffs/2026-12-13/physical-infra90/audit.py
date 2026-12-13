"""十月定本的文本和字段核对。不能替代 Lean 的依赖检查。"""
from __future__ import annotations

from hashlib import sha256
from pathlib import Path
import argparse

COMMIT = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
DEFAULT = Path("/tmp/ym-column-october-audit") / f"OpenAI-YM-20261028-{COMMIT}"
MANIFEST = "7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329"
REPEAT = "PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/"
ANCHORS = {
    "Independent/ConstructionRun": ["def fundedRun", "(constructionRun hG hb).choose"],
    "FullVolume/Stage/Crests": ["structure Campaign", "gains : Muse.Plato", "goes"],
    "R2I/Campaign/Accepted": ["structure Funded", "stoves : OPE.Therm.Poetry"],
    "Org/Input": ["structure Alloy", "prices : Priced delay", "structure Assembly", "Stock.consumes"],
    "Price/Intent": ["structure Delays", "betaEntry", "scaleEntry", "shells", "growth",
                     "structure Bar", "structure Wait", "structure Paid", "paysHigher", "volume m i"],
    "Price/Length": ["def Bar.bill", "theorem Bar.allocated", "theorem Bar.enters"],
    "PCalc/Band": ["structure Directed", "structure Program", "begins", "advances"],
    "PCalc/Loop": ["structure Planned", "cap N m", "retains N m p", "loopCap"],
    "PREC/Stacks": ["structure Horizon", "structure Suffices"],
    "Overlay/Schedule": ["def Priced", "W.betaEntry", "W.scaleEntry", "Vac.fiat", "theorem consumes"],
    "Gauge/Colors": ["def curvature", "G.projectColor", "project_colorMat"],
    "Gauge/Curvature": ["curvature_norm", "G.chord", "leading_curvature"],
    "RG/PathActions": ["structure Bounds", "metric_zero", "loop_jets", "def eval",
                      "G.adjoint (travel", "def ellTerms", "def kept", "def clipped", "kink"],
    REPEAT + "Roost/Foundry": ["structure Factor", "Use.from_menu", "Rain.glazing", "Use.supplier",
                              "UVNext.CouplingReset.program", "R.machine.prices"],
    REPEAT + "Roof/Income": ["structure Sheltered", "Touring", "Opera.Treble", "Pew", "Height.Rich",
                             "Height.Tenement"],
    REPEAT + "Roof/Honey": ["structure WorksIn", "Autumn", "lemma volumic"],
    REPEAT + "Roof/Porch": ["structure Autumn", "allot", "sizes", "betaEntry", "shells", "growth"],
    REPEAT + "Venue": ["structure Touring", "Cadence", "Sustained", "Use.Machine", "Service.simpleOrigins",
                       "Bid.Sworn", "Receiving"],
    REPEAT + "Pane/Divisors": ["def AsDivisors", "theorem Wait.engine", "scaleEntry"],
    REPEAT + "Rain/Glazing": ["lemma glazing", "WorksIn", "AsDivisors"],
    "AnalyticBridge/VERIFIED_RESET_STEP/Downstream": ["structure Machine", "ready : B.bake",
                     "prices : PricedReset", "structure Offering", "abbrev Origins", "supplier"],
    "UVNext/COUPLING_RESET/Prices": ["def PricedReset", "Sensor", "a.clock.allowance m", "q.radius j i"],
    "FullVolume/Rise/Yes": ["structure Purch", "Start.Allows", "def Credit", "Paid W a"],
    "FullVolume/Rise/Lemon": ["lemma plenty", "Purch", "metric"],
    "PhysicalNext/SERVICE/Mixer": ["abbrev simpleOrigins", "lemma origins"],
    "Shoot/Criteria": ["structure Lives", "structure Starter", "structure Relays", "structure Issues"],
}
CONSUMES = {
    "Org/Input", "MergeProof/Stove", "MergeProof/Inns", "Extra/MULTISOURCE_BOUNDS/Schedule",
    "Further/PHYSICAL_PERIOD_LIMIT_F933/Joint", "Overlay/Assembly", "FullVolume/Hearth",
    "Next/SCHEDULE/Levels",
}


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=DEFAULT)
    source = parser.parse_args().source
    manifest = (source / "SOURCES.sha256").read_bytes()
    require(sha256(manifest).hexdigest() == MANIFEST, "清单摘要不同")
    indexed = {name: digest for digest, name in
               (line.split(maxsplit=1) for line in manifest.decode().splitlines() if line)}
    hits: set[str] = set()
    seen: set[str] = set()
    total = 0
    for path, digest in indexed.items():
        if not path.startswith("YM/") or not path.endswith(".lean"):
            continue
        total += 1
        blob = (source / path).read_bytes()
        require(sha256(blob).hexdigest() == digest, f"清单不符 {path}")
        text = blob.decode()
        key = path[3:-5]
        if "Stock.consumes" in text:
            hits.add(key)
        if key not in ANCHORS:
            continue
        seen.add(key)
        for term in ANCHORS[key]:
            require(term in text, f"缺少 {key} 中的 {term}")
        if key in {"PCalc/Band", REPEAT + "Rain/Glazing", "AnalyticBridge/VERIFIED_RESET_STEP/Downstream"}:
            for term in ("Stock.Priced", "Stock.consumes"):
                require(term not in text, f"发现直接引用 {key} {term}")
    require(hits == CONSUMES, f"Stock.consumes 集合变化 {hits ^ CONSUMES}")
    require(seen == set(ANCHORS), f"缺少定点文件 {set(ANCHORS) - seen}")
    print(f"YM 源文件 {total}，清单 SHA-256 与逐文件摘要通过")
    print(f"定点文件 {len(seen)}，文本锚点 {sum(map(len, ANCHORS.values()))}")
    print("Stock.consumes 的显式引用")
    print(*sorted(hits), sep="\n")
    print("只核对定本文本。未重编译拆包，未排除别名或传递依赖。")


if __name__ == "__main__":
    main()
