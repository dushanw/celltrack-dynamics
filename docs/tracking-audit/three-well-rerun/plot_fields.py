"""Overlay the measured incoming tracklet steps on a common raw frame of all three wells."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from skimage.segmentation import find_boundaries
import tifffile
import zarr


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("matched",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    t=28  # source frame 172
    fig,axes=plt.subplots(3,3,figsize=(9.5,9.5),layout="constrained")
    for i,well in enumerate(["E5","A6","E1"]):
        folder=args.matched/well
        image=tifffile.memmap(folder/"field.tif",mode="r")[t]
        for ax in axes[i]:
            ax.imshow(image,cmap="gray",vmin=0,vmax=255)
            ax.set(xlim=(-.5,511.5),ylim=(511.5,-.5),xticks=[],yticks=[])
            ax.plot([12,62],[492,492],lw=2.2,color="white")
        axes[i,0].set_ylabel(well)
        for k,tag in enumerate(["standard","retain_static"],1):
            out=folder/tag
            d=pd.read_parquet(out/"analysis/states_hoct.parquet")
            nodes=d.set_index("node_id")
            labels=zarr.open_array(out/"masks.zarr",mode="r")[t]
            border=find_boundaries(labels,mode="outer")
            rgba=np.zeros((*labels.shape,4))
            rgba[border]=(.18,.82,.9,.68)
            ax=axes[i,k]
            ax.imshow(rgba)
            current=d[d.frame==t]
            edges=current[current.step_frames==1]
            parent=nodes.loc[edges.parent_node,["x","y"]].to_numpy()
            xy=edges[["x","y"]].to_numpy()
            delta=xy-parent
            agree=(edges.edge_conf_in.ge(.5)&edges.bidir.eq(True)).to_numpy()
            for flag,col in [(True,"#28f48a"),(False,"#ff8c4d")]:
                use=agree==flag
                if use.any():
                    ax.quiver(parent[use,0],parent[use,1],delta[use,0],delta[use,1],
                              color=col,angles="xy",scale_units="xy",scale=1,minlength=1.8,
                              width=.004,headwidth=3.6,headlength=4)
            ax.text(.02,.98,f"{len(current)} objects  ·  {int(agree.sum())}/{len(edges)} steps supported",
                    va="top",transform=ax.transAxes,color="white",fontsize=9,
                    bbox=dict(facecolor="black",alpha=.66,pad=2,edgecolor="none"))
    for ax,title in zip(axes[0],["Raw phase, frame 172","Standard preprocessing","Retain-static preprocessing"]):
        ax.set_title(title,fontsize=12)
    fig.savefig(args.output,dpi=150)


if __name__=="__main__":
    main()
