"""Create the result figures from released point IDs, coordinates and fitted centers."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import TwoSlopeNorm
import numpy as np
from scans import DATA, ROOT, read_scan

INK = "#122e52"
BLUE = "#1059bc"
SLATE = "#476583"
OUT = ROOT / "docs"


def setup():
    candidates = ["Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "PingFang SC",
                  "WenQuanYi Zen Hei", "SimHei"]
    families = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in candidates if f in families), None)
    if not font:
        raise RuntimeError("Install a Chinese font such as Noto Sans CJK SC")
    plt.rcParams.update({"font.family": font, "axes.unicode_minus": False, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": SLATE, "ytick.color": SLATE,
                         "axes.edgecolor": "#d0deed", "font.size": 11})


def table(name, group):
    with (ROOT / "results" / (name + ".csv")).open(encoding="utf-8") as fp:
        return [row for row in csv.DictReader(fp) if row["group"] == group]


def plot_pairs():
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.4))
    fig.subplots_adjust(left=.087, right=.975, top=.83, hspace=.52, bottom=.112)
    fig.text(.037, .929, "球心间距减去干涉仪位移", fontsize=19, weight="bold")
    for ax, group in zip(axes, ["30M", "20261218"]):
        pairs = table("pairs", group)
        suffix = "    ·    根据历史球心复算" if pairs[0]["source"] == "snapshot" else ""
        name = "30M" if group == "30M" else "12 月 18 日"
        ax.set_title(name + suffix, loc="left", color=INK, weight="bold", pad=8, fontsize=12)
        ax.axhspan(-.3, .3, color="#edf5ff", zorder=0)
        for limit in [-.3, .3]:
            ax.axhline(limit, color="#8ba9ca", ls="--", lw=1.1)
        ax.axhline(0, color="#aec3d9", lw=1)
        for mode, color, marker, shift, label in (
            ("xyz", BLUE, "o", -.10, "原始 XYZ"), ("polar", "#107e82", "D", .10, "极坐标重建")):
            rows = [r for r in pairs if r["method"] == "l2" and r["coordinates"] == mode]
            x = np.arange(len(rows))
            e = [float(r["error_mm"]) for r in rows]
            ax.vlines(x + shift, 0, e, color=color, linewidth=1.6, alpha=.8)
            ax.scatter(x + shift, e, s=34, c=color, marker=marker, label=label, zorder=3)
        ax.set(xlim=(-.55, len(x)-.45), ylim=(-.7, .76), yticks=[-.6, -.3, 0, .3, .6])
        ax.set_xticks(x, [r["pos_a"] + "–" + r["pos_b"] for r in rows])
        ax.set_ylabel("偏差 / mm")
        ax.tick_params(length=0, pad=6)
        for s in ax.spines.values():
            s.set_visible(False)
    axes[0].legend(loc="lower right", bbox_to_anchor=(1,1.065), ncol=2, frameon=False,
                   handletextpad=.3, columnspacing=1.4)
    fig.text(.087, .028, "横轴为位置编号对。蓝色带表示 ±0.300 mm 评价范围。两组均采用 DBSCAN 筛选与等权正交拟合。",
             color=SLATE, fontsize=10)
    fig.savefig(OUT / "pairs.png", dpi=180)
    plt.close(fig)


def example():
    row = next(r for r in table("centers", "30M") if r["method"] == "l2"
               and r["coordinates"] == "xyz" and r["pos"] == "1")
    ids = next(r for r in table("selected_ids", "30M") if r["coordinates"] == "xyz" and r["pos"] == "1")
    numbers, clouds, _ = read_scan(DATA / "30M" / row["file"], int(row["n"]))
    selected = set(map(int, ids["point_ids"].split()))
    xyz = clouds["xyz"][[i in selected for i in numbers]]
    c = np.array([float(row[s + "_mm"]) for s in ("cx", "cy", "cz")])
    r = float(row["radius_mm"])
    p = xyz-c
    residual = np.linalg.norm(p, axis=1)-r
    fig = plt.figure(figsize=(10, 4.8))
    fig.text(.04, .91, "30M 位置 1 的球面重构", fontsize=18, weight="bold")
    fig.text(.04, .84, f"625 个扫描点中保留 {len(xyz)} 点，拟合半径 {r:.4f} mm，球面残差 RMS {float(row['surface_rms_mm']):.4f} mm。",
             color=SLATE)
    ax = fig.add_axes([.035,.06,.42,.75], projection="3d")
    u, v = np.mgrid[0:2*np.pi:41j, 0:np.pi:21j]
    ax.plot_wireframe(r*np.cos(u)*np.sin(v), r*np.sin(u)*np.sin(v), r*np.cos(v),
                      color="#8fb0d8", alpha=.56, linewidth=.55)
    ax.scatter(*p.T, s=4, c=BLUE, alpha=.86, depthshade=False)
    ax.scatter(0,0,0,s=48,c=INK,marker="+")
    ax.set_box_aspect((1,1,1),zoom=1.23)
    ax.view_init(elev=18,azim=-88)
    ax.set_axis_off()
    fig.text(.25,.047,"球心设为原点，蓝点为实际覆盖的球冠",ha="center",color=SLATE,fontsize=10)
    # Use an orthonormal basis of the plane tangent to the sampled cap.
    n = np.mean(p, axis=0)
    n /= np.linalg.norm(n)
    tangent = np.cross([0, 0, 1], n)
    tangent /= np.linalg.norm(tangent)
    up = np.cross(n, tangent)
    ax = fig.add_axes([.51,.18,.32,.57])
    im = ax.scatter(p@tangent, p@up, c=residual, cmap="RdBu_r", s=13,
                    norm=TwoSlopeNorm(vcenter=0, vmin=-.6, vmax=.6), linewidth=0)
    ax.set_aspect("equal")
    ax.set_xlabel("球冠切平面横向 / mm")
    ax.set_ylabel("球冠切平面纵向 / mm")
    ax.tick_params(labelsize=9)
    bar = fig.colorbar(im, cax=fig.add_axes([.847,.19,.016,.55]), extend="both")
    bar.set_label("点到球面的有符号残差 / mm", labelpad=7, fontsize=10)
    bar.ax.tick_params(labelsize=9)
    fig.savefig(OUT / "cap.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    setup()
    plot_pairs()
    example()
