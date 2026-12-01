"""Package the two revised A1 web exports with their original TIFF coordinates."""
import argparse
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exports", type=Path)
    p.add_argument("archives", type=Path)
    args = p.parse_args()
    web = HERE.parents[1] / "demo" / "web"
    index = []
    with ZipFile(HERE / "A1-viewer.zip", "w", ZIP_DEFLATED) as z:
        for name in ["index.html", "app.js", "style.css"]:
            s = (web / name).read_text()
            if name == "index.html":
                s = s.replace('href="plate/report.html"', 'href="https://wadduwagelab.com/demos/celltrack/plate/report.html"')
            z.writestr(name, s)
        z.writestr("data/plate.json", "null")
        for clip in ["early", "late"]:
            tag = "A1_" + clip
            folder = args.exports / tag
            archive = json.loads((args.archives / clip / "meta.json").read_text())
            meta = json.loads((folder / "meta.json").read_text())
            y, x, size = archive["crop"]
            delta = (size - meta["size"]) // 2
            meta.update(start=archive["start"], stop=archive["start"] + meta["n_frames"],
                        crop=[y+delta, x+delta, meta["size"]], source=f"well_A1_stack.tif ({clip})")
            index.append(dict(tag=tag, label=f"A1 {clip}, frames {meta['start']}–{meta['stop']-1}"))
            z.writestr(f"data/{tag}/meta.json", json.dumps(meta, allow_nan=False))
            for f in sorted(folder.rglob("*")):
                if f.is_file() and f.name != "meta.json":
                    z.write(f, f"data/{tag}/{f.relative_to(folder)}")
        z.writestr("data/index.json", json.dumps(index))
        z.writestr("README.txt", "Extract the folder. From that folder run python -m http.server 8000 --bind 127.0.0.1 and open http://127.0.0.1:8000/.\n"
                   "Choose early or late A1. Scrub frames, enable masks, or dim unsupported links. "
                   "The two movies cover 56 frames each. Displayed times use original acquisition frame indices.\n")


if __name__ == "__main__":
    main()
