# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the printed snapshots and the online sequences from the same solver output."""
from matplotlib.text import Text

from anim_helper import fig_to_rgb, save_gif
from style import docs, hs, np, plt, save

hs.configure(10, usetex=False, family="libertine")


def data(key):
    return np.loadtxt(docs / "data" / "frames" / (key + ".csv"), skiprows=2, delimiter=",")


def curve(ax, i, x, y, name, every=None, **kwargs):
    style = hs.series(i)
    if every is None:
        style["marker"] = None
    ax.plot(x, y, label=name, **(style | {"markevery": every, "ms": 3.6} | kwargs))


def check(fig, key, canvas=False):
    problems = hs.check_overlaps(fig)
    if problems:
        raise ValueError(f"{key}: {problems}")
    if canvas:
        renderer = fig.canvas.get_renderer()
        for txt in fig.findobj(Text):
            if not txt.get_visible() or not txt.get_text():
                continue
            box = txt.get_bbox_patch() or txt
            bb = box.get_window_extent(renderer)
            if not all(fig.bbox.contains(*xy) for xy in bb.get_points()):
                raise ValueError(f"{key}: clipped {txt.get_text()!r}")


def drawing(fig, key, description):
    check(fig, key)
    save(fig, key, description)


def heading(fig, ax, title):
    if title:
        fig.text(.115, .925, title, va="center", color=hs.NAVY, fontsize=11)
    else:
        handles, labels = ax.get_legend_handles_labels()
        fig.legend(handles, labels, loc="center left", bbox_to_anchor=(.08, .925),
                   ncol=len(labels), borderaxespad=0)


def stamp(fig, text):
    fig.text(.955, .925, text, ha="right", va="center",
             bbox=dict(boxstyle="round,pad=0.32", fc=hs.PAPER, ec=hs.MIST, lw=.8))


def movie(key, description, indices, snapshots, panel, label, xlabel, ylabel,
          title=None, detail=None):
    """The panel function uses identical limits, samples and styles in both editions."""
    assert len(indices) in range(36, 57) and set(snapshots) <= set(indices)
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(hs.WIDTH, 2.35), layout="none")
    fig.subplots_adjust(left=.115, right=.975, bottom=.225, top=.79 if title else .715, wspace=.18)
    for ax, j in zip(axes, snapshots, strict=True):
        panel(ax, j)
        ax.set_title(label(j), loc="center", pad=5)
    axes[0].set_ylabel(ylabel)
    fig.supxlabel(xlabel, fontsize=10, y=.005)
    if title is None:
        handles, labels = axes[-1].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", ncol=len(labels), borderaxespad=0)
    drawing(fig, key, description)

    fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.05), dpi=150, layout="none")
    fig.subplots_adjust(left=.145, right=.955, bottom=.185, top=.81)
    fig.patch.set_facecolor(hs.PAPER)
    frames = []
    for j in indices:
        ax.clear()
        ax.set_facecolor(hs.PAPER)
        panel(ax, j)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        if not frames:
            heading(fig, ax, title)
            stamp(fig, label(j))
            limits = ax.get_xlim(), ax.get_ylim()
        caption = label(j) if detail is None else f"{label(j)}     {detail(j)}"
        fig.texts[-1].set_text(caption)
        assert limits == (ax.get_xlim(), ax.get_ylim())
        check(fig, key, canvas=True)
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    encode(key, frames)


def encode(key, frames, field=False):
    path = save_gif(frames, docs / "figures" / (key + ".gif"), fps=16,
                    end_hold_ms=500, max_colors=112 if field else 64,
                    dither=field)
    print(f"{key}: {len(frames)} frames, {path.stat().st_size} bytes, no overlaps", flush=True)
    if not 80_000 <= path.stat().st_size <= 450_000:
        raise ValueError(f"{key}: animation outside the target range")


def paired(key, description, indices, snapshots, panel, label, xlabel, ylabels, upper_xlabel=None):
    """Top panels carry elevation. The panels below magnify differences."""
    assert 36 <= len(indices) <= 56 and set(snapshots) <= set(indices)
    fig, axes = plt.subplots(2, 3, sharex=False if upper_xlabel else "col", sharey="row",
                             figsize=(hs.WIDTH, 4.13 if upper_xlabel else 3.6), layout="none")
    fig.subplots_adjust(left=.14, right=.974, top=.803, bottom=.154, hspace=.58 if upper_xlabel else .19, wspace=.17)
    for pair, j in zip(axes.T, snapshots, strict=True):
        panel(*pair, j)
        pair[0].set_title(label(j), loc="center", pad=5)
    for ax, text in zip(axes[:,0], ylabels):
        ax.set_ylabel(text)
    if upper_xlabel:
        axes[0,1].set_xlabel(upper_xlabel)
    fig.supxlabel(xlabel, y=.003, fontsize=10)
    handles, labels = axes[1,0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=len(labels), borderaxespad=0)
    drawing(fig, key, description)

    fig, axes = plt.subplots(2, 1, sharex=not upper_xlabel, figsize=(hs.WIDTH, 3.4), dpi=150, layout="none")
    fig.subplots_adjust(left=.152, right=.95, top=.83, bottom=.157, hspace=.71 if upper_xlabel else .17)
    fig.patch.set_facecolor(hs.PAPER)
    frames = []
    for j in indices:
        for ax, text in zip(axes, ylabels):
            ax.clear()
            ax.set_facecolor(hs.PAPER)
            ax.set_ylabel(text)
        panel(*axes, j)
        if upper_xlabel:
            axes[0].set_xlabel(upper_xlabel)
        axes[1].set_xlabel(xlabel)
        bounds = [a.get_xlim() + a.get_ylim() for a in axes]
        if not frames:
            heading(fig, axes[1], None)
            stamp(fig, label(j))
            limits = bounds
        fig.texts[-1].set_text(label(j))
        assert bounds == limits
        check(fig, key, canvas=True)
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    encode(key, frames)
