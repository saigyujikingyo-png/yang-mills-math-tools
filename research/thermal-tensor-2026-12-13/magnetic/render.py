"""Render the independent catalogue with the project's card renderer, if present."""
from pathlib import Path
import sys
import json

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/"math_tools"))
import library


def render():
    c=json.loads((HERE/"catalog.json").read_text())
    paths=[p for card in c["cards"].values() for p in card["notes"]]
    library.ROOT=HERE
    library.link=lambda path,title=None:f"[{title or path}]({path})"
    rows=[dict(id="3",scope="独立热谱张量",paths=paths)]
    txt=library.render_stage_cards(c,{},rows,"3","3")
    return (txt.replace("# 第 3 阶段的数学工具卡","# 空间磁面、信息和旋转的独立工具卡")
               .replace("从项目根目录运行","从本目录运行"))


if __name__=="__main__":
    print(render(),end="")
