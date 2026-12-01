"""Trace three visually flagged A6/B6 structures through mask proposal and cleaning."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from skimage.segmentation import find_boundaries
import tifffile

from celltrack.common import load_config
from celltrack.ingest import temporal_median_background, bubble_mask_from_background
from celltrack.segment import load_model, segment_frame, clean_masks

# Pixel boxes in the 512 px audit field at movie x=y=1280.
BOXES = {"A6":[("lower right",380,512,424,512)],
         "B6":[("upper left",0,134,0,106),("bottom",432,512,290,417)]}
SETTINGS = [("Standard",2,True,512,.4,0.), ("Retain static",64,False,512,.4,0.),
            ("Larger field",64,False,1024,.4,0.), ("Flow filter off",64,False,512,0.,0.),
            ("Score cutoff −2",64,False,512,.4,-2.)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("movies",type=Path)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    cfg = load_config()
    cfg["segmentation"]["device"] = "cuda"
    model = load_model(cfg)
    rows = []
    fig,axes = plt.subplots(3,len(SETTINGS)+1,figsize=(13,6.7),layout="constrained")
    ir = 0
    for well,boxes in BOXES.items():
        movie = tifffile.memmap(args.movies/f"well_{well}_stack.tif",mode="r")
        context = movie[:,1024:2048,1024:2048]
        med = temporal_median_background(context,48,0)
        original = np.asarray(context[144])
        ref = gaussian_filter(med,2)
        artifact = bubble_mask_from_background(ref,15)
        raw = original[256:768,256:768]
        for j,(name,y0,y1,x0,x1) in enumerate(boxes):
            axes[ir+j,0].imshow(raw[y0:y1,x0:x1],cmap="gray",vmin=0,vmax=255)
            axes[ir+j,0].set_ylabel(f"{well}, {name}")
        score_maps = {}
        for k,(label,sigma,apply,side,flow,cell_score) in enumerate(SETTINGS,1):
            bg = ref if sigma==2 else gaussian_filter(med,sigma)
            flat = np.clip(original * (np.median(bg)/np.clip(bg,1,None)),0,255).astype(np.uint8)
            cy = (1024-side)//2
            sl = slice(cy,cy+side)
            cfg["segmentation"].update(flow_threshold=flow,cellprob_threshold=cell_score,apply_bubble_mask=apply)
            proposed = segment_frame(model,flat[sl,sl],cfg)
            # The raw cell-score image is upstream of the flow-consistency
            # and area filters. Evaluate it on exactly the same normalized input.
            if (sigma,side) not in score_maps:
                _, flow_data, _ = model.eval(flat[sl,sl], batch_size=16, normalize=True, compute_masks=False)
                scores = np.asarray(flow_data[2]).squeeze()
                if scores.shape != proposed.shape:
                    raise ValueError(f"Cellpose score map shape {scores.shape} differs from mask shape {proposed.shape}")
                score_maps[sigma,side] = scores[256:768,256:768] if side==1024 else scores
            scores = score_maps[sigma,side]
            cells,_ = clean_masks(proposed,artifact[sl,sl],cfg)
            if side == 1024:
                proposed = proposed[256:768,256:768]
                cells = cells[256:768,256:768]
            for j,(name,y0,y1,x0,x1) in enumerate(boxes):
                idx = np.s_[y0:y1,x0:x1]
                cand, accepted = proposed[idx],cells[idx]
                rows.append(dict(well=well,frame=144,location=name,setting=label,
                                 x=1280+x0,y=1280+y0,width=x1-x0,height=y1-y0,
                                 input_size_px=side,bg_sigma_px=sigma,exclude_artifact=apply,
                                 flow_threshold=flow,cell_score_cutoff=cell_score,
                                 field_accepted_labels=len(np.unique(cells[cells>0])),proposal_pixels=int((cand>0).sum()),
                                 accepted_pixels=int((accepted>0).sum()),
                                 positive_cell_score_pixels=int((scores[idx]>0).sum()),
                                 max_cell_score=float(scores[idx].max()),
                                 proposal_labels=len(np.unique(cand[cand>0])),
                                 accepted_labels=len(np.unique(accepted[accepted>0]))))
                ax = axes[ir+j,k]
                ax.imshow(raw[idx],cmap="gray",vmin=0,vmax=255)
                outlines = find_boundaries(cells,mode="outer")[idx]
                overlay = np.zeros((*outlines.shape,4))
                overlay[outlines] = [.08,.92,.72,.95]
                ax.imshow(overlay)
        ir += len(boxes)
    for ax,title in zip(axes[0],["Raw phase"]+[r[0] for r in SETTINGS]):
        ax.set_title(title,fontsize=11)
    for ax in axes.flat:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.savefig(args.out/"coculture_cluster_check.jpg",dpi=145)
    pd.DataFrame(rows).to_csv(args.out/"coculture_cluster_check.csv",index=False)


if __name__=="__main__":
    main()
