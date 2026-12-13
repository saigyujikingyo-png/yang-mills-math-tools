"""Optional public-source snapshot. Read project feeds without updating shared state."""
from pathlib import Path
from tempfile import TemporaryDirectory
import contextlib
import io
import json
import runpy
import shutil
import sys
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parent
toolroot = HERE.parents[1] / "math_tools"
sys.path.insert(0, str(toolroot))
import library
import feeds


def snapshot():
    with TemporaryDirectory(dir=HERE) as temp:
        cache=Path(temp)
        source=library.STATE/"feeds.json"
        if source.exists():
            shutil.copyfile(source,cache/source.name)
        library.STATE=feeds.STATE=cache
        out=io.StringIO()
        sys.argv=[str(toolroot/"tool.py"),"feeds"]
        with contextlib.redirect_stdout(out):
            try:
                runpy.run_path(sys.argv[0],run_name="__main__")
            except SystemExit as e:
                if e.code:
                    raise
        raw=json.loads(out.getvalue())
        result=[]
        for label in feeds.SOURCES:
            row=raw[label]
            stamp=datetime.fromtimestamp(row["checked"],timezone.utc)
            items=[i["url"] for i in row.get("items",[]) if i.get("url","").startswith(
                ("https://github.com/","https://inspirehep.net/","https://arxiv.org/"))]
            result.append(dict(source=label,status=row["status"],
                               checked=stamp.strftime("%Y-%m-%d %H:%M UTC"),links=items[:3]))
        return result


if __name__=="__main__":
    print(json.dumps(snapshot(),ensure_ascii=False,indent=2))
