"""Apply the size-only review rule to identical-window published demo excerpts."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from PIL import Image

from celltrack.common import Units
from celltrack.proximity import proximity_screen

HERE = Path(__file__).resolve().parent
BASE = "https://wadduwagelab.com/demos/celltrack/data"
WELLS = ["A6", "B6", "E1", "F1"]


def fetch(path, url):
    if not path.exists():
        with urlopen(url, timeout=30) as response:
            data = response.read()
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(data)
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache", type=Path)
    ap.add_argument("--movies", type=Path, help="raw TIFF directory for visual review")
    args = ap.parse_args()
    rows, episodes = [], []
    for well in WELLS:
        folder = args.cache / well
        def get(name):
            return fetch(folder / name, f"{BASE}/{well}/{name}")
        meta = json.loads(get("meta.json").read_text())
        tracks = json.loads(get("tracks.json").read_text())["tracks"]
        by_frame = [[] for _ in range(meta["n_frames"])]
        markers = []
        for tr in tracks:
            rgb = int.from_bytes(bytes(tr["color"]), "big")
            tid = tr["id"]
            for point in tr["pts"]:
                by_frame[point[0]].append((rgb,tid))
                markers.append((point[0], tid+1, tid))
        frames = range(meta["n_frames"])
        with ThreadPoolExecutor(4) as pool:
            files = list(pool.map(get, [f"masks/{t:03d}.png" for t in frames]))
        masks = []
        dropped = 0
        for t,file in enumerate(files):
            rgba = np.asarray(Image.open(file).convert("RGBA"))
            rgb = rgba[:,:,0].astype(np.int32)*65536 + rgba[:,:,1].astype(np.int32)*256 + rgba[:,:,2]
            colors, inverse = np.unique(rgb, return_inverse=True)
            colored = pd.DataFrame(by_frame[t], columns=["rgb","id"])
            # The viewer's palette can repeat. Ambiguous colours provide no identity.
            dup = colored.rgb.duplicated(keep=False)
            dropped += int(dup.sum())
            lookup = (colored[~dup].set_index("rgb").id + 1).reindex(colors).fillna(0).to_numpy(dtype=np.int32)
            masks.append(np.where(rgba[:,:,3] > 0, lookup[inverse].reshape(rgb.shape), 0))
        d = pd.DataFrame(markers, columns=["frame","label","track_id"])
        for large in (300,400):
            counts, events = proximity_screen(masks, d, Units(meta["frame_interval_min"], meta["pixel_size_um"]), large_area=large)
            rows.append(dict(well=well, movie_start=meta["start"], movie_stop=meta["stop"],
                             crop_y=meta["crop"][0], crop_x=meta["crop"][1], crop_size=meta["size"],
                             ambiguous_colour_observations=dropped, **counts))
            episodes.append(events.assign(well=well, large_area_um2=large,
                                          first_frame=events.first_frame+meta["start"],
                                          last_frame=events.last_frame+meta["start"]))
    pd.DataFrame(rows).to_csv(HERE / "coculture_screen.csv", index=False, float_format="%.6g")
    events = pd.concat(episodes)
    events.to_csv(HERE / "coculture_episodes.csv", index=False)
    if args.movies:
        plot_candidates(events, args.cache, args.movies)


def plot_candidates(events, cache, movies):
    """First repeated episode by time in each well with a positive candidate."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import tifffile

    selected = events[(events.observations >= 2) & (events.large_area_um2 == 300)].sort_values(
        ["well", "first_frame", "small_id", "large_id"]).groupby("well").head(1)
    fig, axes = plt.subplots(len(selected), 2, figsize=(5.2, 2.6 * len(selected)), squeeze=False,
                             layout="constrained")
    for row, episode in enumerate(selected.itertuples()):
        path = cache / episode.well
        meta = json.loads((path / "meta.json").read_text())
        tracks = {t["id"]: t for t in json.loads((path / "tracks.json").read_text())["tracks"]}
        y0, x0, size = meta["crop"]
        movie = tifffile.memmap(movies / f"well_{episode.well}_stack.tif", mode="r")
        source = tracks[episode.small_id]
        target = tracks[episode.large_id]
        f0 = episode.first_frame - meta["start"]
        points = [p[1:3] for t in [source,target] for p in t["pts"] if p[0] == f0]
        x, y = np.clip(np.mean(points,axis=0).astype(int)-64, 0, size-128)
        for k in range(2):
            f = episode.first_frame+k
            ax = axes[row,k]
            ax.imshow(movie[f, y0+y:y0+y+128, x0+x:x0+x+128], cmap="gray", vmin=0, vmax=255)
            rgba = np.asarray(Image.open(path / "masks" / f"{f0+k:03}.png").convert("RGBA"))[y:y+128,x:x+128]
            for tr, color in [(source, "#34d9be"), (target, "#ff9745")]:
                mask = (rgba[:,:,:3] == tr["color"]).all(axis=2) & (rgba[:,:,3] > 0)
                ax.contour(mask.astype(int), levels=[0.5], colors=[color], linewidths=1)
            ax.plot([4,24],[120,120],color="white",lw=2)
            ax.set_title(f"{episode.well}   ·   frame {f}")
            ax.set(xticks=[], yticks=[], xlim=(-.5,127.5), ylim=(127.5,-.5))
    fig.savefig(HERE / "proximity_review.jpg",dpi=140)


if __name__ == "__main__":
    main()
