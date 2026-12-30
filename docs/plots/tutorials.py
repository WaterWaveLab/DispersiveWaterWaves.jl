# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Computed waves in the tutorial chapter, with one set of states for screen and print."""

from frames import (check, curve, data, drawing, encode, fig_to_rgb, hs, movie,
                    np, paired, plt, stamp)


def legend(ax, n):
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.012), ncol=n, borderaxespad=0)


def water(ax, x, level, lower):
    ax.fill_between(x, lower, level, color=hs.TEAL, alpha=.17, lw=0)
    curve(ax, 0, x, level, None, lw=1.55)


def wall():
    t, x, η, depth, top = data("harbour").reshape(51,-1,5).transpose(2,0,1)
    x, t, d, z = x[0], t[:,0], depth[0,0], top[0,0]
    assert η[:,-1].argmax() == 25
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.45))
    water(ax, x, η[0], -d)
    ax.plot([0,160], [-d,-d], lw=2, color=hs.OCHRE, label="Bed")
    ax.plot([160,160], [-d,z], lw=3, color=hs.SLATE, label="Wall")
    ax.axhline(0, lw=.85, color=hs.SLATE, ls=":")
    ax.axhline(z, lw=1, color=hs.WINE, ls="--", label="Wall top")
    ax.set(xlim=(0,163), ylim=(-4.4,4.1), xticks=[0,40,80,120,160], yticks=[-4,0,1.6,z],
           xlabel="Position (m)", ylabel="Height above still water (m)")
    legend(ax, 3)
    drawing(fig, "harbour_section", "A 1.6 m solitary wave starts midway along a 160 m flume. The wall top is 3.65 m above still water.")

    time, level, threshold = data("wall_gauge").T
    assert np.isclose(level.max(),η[25,-1])
    near = np.abs(time - time[level.argmax()]) < .18
    fig, (a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.48))
    for ax, mask in ((a,slice(None)),(b,near)):
        ax.axhline(threshold[0],color=hs.WINE,ls="--",lw=1.2)
        curve(ax,0,time[mask],level[mask],None,1 if ax is b else None)
        ax.set_xlabel("Time (s)")
    a.set(xticks=[0,5,10,15,20], yticks=[0,1,2,3,3.65], ylabel="Wall level (m)")
    a.set_title("Whole record")
    b.set_title("Highest readings")
    b.set(xticks=[10.9,11.05,11.2],ylim=(min(level[near])-.015,3.68))
    drawing(fig, "wall_gauge", "Magnifying the highest readings resolves the 6.7 centimetres left below the wall top in the Serre computation.")

    def section(ax, j):
        water(ax, x, η[j], -d)
        ax.axhline(z, color=hs.WINE, ls="--", lw=1.1)
        ax.axhline(0, color=hs.SLATE, ls=":", lw=.8)
        ax.plot([160,160], [-d,z], lw=2.8, color=hs.OCHRE)
        ax.set(xlim=(55,163), ylim=(-.34,4.02), xticks=[60,110,160], yticks=[0,1.6,z])
    movie("wall_return", "The Serre wave climbs the right wall, stops short of its crest and reflects.",
          range(51), (0,25,50), section, lambda j: f"t = {t[j]:.2f} s",
          "Position (m)", "Elevation (m)", title="Serre wave",
          detail=lambda j: f"Wall level {η[j,-1]:z.2f} m")


def digits():
    x, h, u = data("initial_pair").T
    fig, (a,b) = plt.subplots(1,2, figsize=(hs.WIDTH, 2.3))
    for ax, y, ylabel, i in ((a,h,"Elevation (m)",0), (b,u,"Velocity (m/s)",2)):
        ax.axhline(0, color=hs.MIST, lw=.8)
        curve(ax, i, x, y, None, (4,12))
        ax.set(xlim=(0,120), xticks=[0,35,85,120], xlabel="Position (m)", ylabel=ylabel)
    drawing(fig, "opposing_crests", "Two positive crests start 50 m apart. Their depth-averaged velocities point in opposite directions.")

    t, x, coarse, medium, fine, ref = data("meetings").reshape(241,257,6).transpose(2,0,1)
    t, x = t[:,0], np.r_[x[0],120.]
    def closed(f):
        return np.column_stack((f, f[:,0]))
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.98))
    peaks = ax.contourf(x, t, closed(ref), levels=np.arange(-.10,1.91,.1), cmap="cavity")
    ax.set(xticks=range(0,121,20), yticks=range(0,61,10), xlabel="Position (m)", ylabel="Time (s)")
    fig.colorbar(peaks, ax=ax, ticks=[0,.5,1,1.5], label="Elevation (m)")
    drawing(fig, "five_meetings", "Five collisions appear where two ridges meet on the periodic channel during one minute.")

    series = [1000*np.max(np.abs(v-ref),axis=1) for v in (coarse,medium,fine)]
    surface = closed(ref)
    def gaps(a,b,j):
        water(a,x,surface[j],0)
        a.set(ylim=(-.16,1.97), yticks=[0,1], xlim=(0,120), xticks=[0,60,120])
        b.axhline(.3, color=hs.SLATE, ls=":", lw=.85)
        for k, y, n in zip((1,2,0),series,(65,129,257)):
            curve(b,k,t[1:j+1],y[1:j+1],f"{n} nodes",[j-1],lw=1.25)
        b.set(xlim=(0,62), xticks=[0,30,60], yscale="log", ylim=(1e-6,80), yticks=[1e-5,1e-2,10])
        b.minorticks_off()
    paired("grid_return", "During the fifth encounter, almost identical surfaces differ by millimetres from the 513-node calculation.",
           range(192,241), (192,204,240), gaps, lambda j: f"t = {t[j]:g} s",
           "Elapsed time (s)", ("Elevation (m)", "Max gap (mm)"), upper_xlabel="Position (m)")


def equation():
    kd, kdv, bbm, sgn, isgn, wh = data("phase_speeds").T
    fig, (a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.75))
    a.axhline(0, lw=.9, color=hs.MIST)
    for ax, v, i, name in ((a,wh,0,"Whitham"), (a,kdv,1,"KdV"), (a,bbm,2,"BBM"),
                            (b,wh,0,"Whitham"), (b,sgn,3,"SGN"), (b,isgn,4,"Improved SGN")):
        curve(ax,i,kd,v,name,(6,29))
    for ax in (a,b):
        ax.set(xlabel="Wavenumber × depth", xlim=(0,4.52), xticks=[0,1,2,3,4])
    a.set(ylabel="Speed / long-wave speed", ylim=(-2.5,1.08), yticks=[-2,-1,0,1])
    b.set(ylim=(.31,1.04), yticks=[.4,.6,.8,1])
    handles, labels = a.get_legend_handles_labels()
    h2, l2 = b.get_legend_handles_labels()
    fig.legend(handles+h2[1:],labels+l2[1:], ncol=5, loc="outside upper center",
               fontsize=8.6, columnspacing=1, handlelength=1.9)
    drawing(fig, "trough_speeds", "The KdV speed changes sign. The other four linear speeds remain positive on the same band.")

    t, x, wh, nw, improved, ref = data("trough").reshape(49,-1,6).transpose(2,0,1)
    x,t = x[0], t[:,0]
    def models(a,b,j):
        water(a,x,ref[j],0)
        a.axhline(0, color=hs.SLATE, lw=.7, ls=":")
        a.set(xlim=(90,120), ylim=(-.218,.134), yticks=[-.2,0,.1])
        for i,u,name in ((1,wh,"Whitham"), (2,nw,"Nwogu"), (4,improved,"Improved SGN")):
            curve(b,i,x,1000*(u[j]-ref[j]),name,lw=1.32)
        b.set(xlim=(90,120), xticks=[90,105,120], ylim=(-30,30), yticks=[-20,0,20])
    paired("trough_motion", "The upper surface is the Whitham–Green–Naghdi solution. The lower curves subtract it from three other solutions.",
           range(49), (0,24,48), models, lambda j: f"t = {t[j]:.2f} s",
           "Position (m)", ("Elevation (m)", "Difference (mm)"))


def front():
    x, η, u, bank = data("canal").T
    fig, (a,b) = plt.subplots(1,2, figsize=(hs.WIDTH,2.3))
    water(a,x,η,0)
    a.axhline(bank[0],color=hs.WINE,ls="--",lw=1.2)
    a.set(ylabel="Elevation (m)", yticks=[0,.2,.4,.55], ylim=(-.03,.61))
    curve(b,2,x,u,None,(6,28))
    b.set(ylabel="Current (m/s)", ylim=(-.04,.91), yticks=[0,.4,.8])
    for ax in (a,b):
        ax.set(xlim=(0,400), xticks=[0,80,200,400], xlabel="Position (m)")
    drawing(fig, "canal_inflow", "The 40 cm plateau has a gentle rear slope, a steep front at 200 m and a following current.")

    t, x, sgn, rsv = data("undulations").reshape(51,-1,4).transpose(2,0,1)
    t, x = t[:,0], x[0]
    def profile(ax,j):
        ax.fill_between(x,0,sgn[j],color=hs.TEAL,alpha=.17,lw=0)
        curve(ax,0,x,sgn[j],"SGN",lw=1.5)
        curve(ax,2,x,rsv[j],"RSV",lw=1.35)
        ax.axhline(bank[0],color=hs.WINE,ls="--",label="Bank",lw=1.15)
        ax.set(xlim=(180,325), xticks=[190,250,310], ylim=(-.03,.7), yticks=[0,.2,.4,.55])
    movie("bore_crests", "The leading Serre crest rises above the bank while the regularised Saint-Venant front stays below it.",
          range(51), (0,30,50), profile, lambda j: f"t = {t[j]:g} s",
          "Position (m)", "Elevation (m)", detail=lambda j: f"Peak {sgn[j].max():.3f} m")


def oblique():
    t, x, y, η = data("oblique").reshape(49,81,81,4).transpose(3,0,1,2)
    assert np.allclose(x[0], np.arange(81)*64/81)
    assert np.allclose(y[0], np.arange(81)[:,None]*256/81)
    # Both grids have odd length. Padding the centred Fourier series adds
    # no modes and lets us take the slice at exactly y = 192 m.
    def interpolate(h):
        c = np.fft.fftshift(np.fft.fft2(h))
        padded = np.pad(c, ((284,283),(122,121)))
        fine = np.fft.ifft2(np.fft.ifftshift(padded)).real*32
        assert np.max(np.abs(fine[::8,::4]-h)) < 1e-13
        return np.pad(fine,((0,1),(0,1)),mode="wrap")

    u, v = np.linspace(0,64,325), np.linspace(0,256,649)
    levels = np.linspace(0,.13,14)
    levels[0] = -.00001
    def colour(ax, y, surface):
        return ax.contourf(y, u, surface.T, levels=levels, cmap="cavity", vmin=0, vmax=.13)
    fig, ax = plt.subplots(figsize=(hs.WIDTH,2.12))
    field = colour(ax,v,interpolate(η[0]))
    ax.set(aspect="equal", xlabel="Transverse position  $y$ (m)", ylabel="$x$ (m)",
           xticks=[0,64,128,192,256], yticks=[0,32,64])
    fig.colorbar(field,ax=ax,ticks=[0,.05,.1],label="Elevation (m)",shrink=.8)
    drawing(fig, "crest_angle", "The initial KP-II line crest slopes down by 64 m as the transverse coordinate increases by 256 m. Opposite edges meet.")

    strip = slice(405,568)
    y = v[strip]
    cuts = [interpolate(h)[strip].copy() for h in η]
    assert np.isclose(y[81],192) and min(h.min() for h in cuts)>levels[0]
    assert max(h.max() for h in cuts)<levels[-1]
    def map_at(ax,j):
        image = colour(ax,y,cuts[j])
        ax.set(aspect="equal",xticks=[160,192,224],yticks=[0,32,64])
        return image

    def label(j):
        return f"t = {t[j,0,0]:g} s"
    key = "oblique_travel"
    fig, axes = plt.subplots(1,3,sharey=True,figsize=(hs.WIDTH,2.26),layout="none")
    fig.subplots_adjust(left=.09, right=.81, top=.855, bottom=.22, wspace=.27)
    for j,ax in zip((0,24,48),axes):
        image = map_at(ax,j)
        ax.set_title(label(j),loc="center",pad=5)
    axes[0].set_ylabel("$x$ (m)")
    fig.text(.45,.028,"Transverse position  $y$ (m)",ha="center")
    fig.colorbar(image,cax=fig.add_axes([.845,.248,.019,.583]),ticks=[0,.05,.10],label="Elevation (m)")
    drawing(fig,key,"The oblique wave moves across a 64 m square in 24 seconds. All three panels use the same elevation scale.")

    fig,(a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,3.25),layout="none",dpi=150,
                             gridspec_kw={"width_ratios":[1,1.17]})
    fig.subplots_adjust(left=.084,right=.953,top=.80,bottom=.19,wspace=.62)
    fig.patch.set_facecolor(hs.PAPER)
    fig.text(.077,.922,"KP-II wave and section at $y$ = 192 m",color=hs.NAVY,va="center")
    stamp(fig,label(0))
    frames = []
    for j, h in enumerate(cuts):
        for ax in (a,b):
            ax.clear()
            ax.set_facecolor(hs.PAPER)
        image = map_at(a,j)
        a.set(xlabel="$y$ (m)",ylabel="$x$ (m)")
        if not frames:
            bar = fig.add_axes([.408,.216,.017,.556],facecolor=hs.PAPER)
            fig.colorbar(image,cax=bar,ticks=[0,.05,.10])
        water(b,u,h[81],0)
        b.set(xlim=(0,64),ylim=(-.004,.135),xticks=[0,32,64],yticks=[0,.05,.10],
              xlabel="$x$ (m)",ylabel="Elevation (m)")
        fig.texts[-1].set_text(label(j))
        check(fig,key,canvas=True)
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    encode(key,frames,field=True)


def discretizations():
    x, ring, wall = data("ring").T
    fig,ax = plt.subplots(figsize=(hs.WIDTH,2.55))
    ax.axhline(0, color=hs.MIST, lw=.8)
    curve(ax,0,x,wall,"Reflecting wall",(2,4))
    curve(ax,1,x,ring,"Periodic ends",(2,4))
    ax.set(xlim=(-.2,20.2),xticks=[0,3,10,17,20],xlabel="Position",
           ylabel="Elevation / initial height")
    legend(ax,2)
    drawing(fig,"wall_or_ring","At time nine the reflected BBM pulse is near 17. Joining the ends puts the crest of the linear comparison near 3.")

    table = data("grids")
    names = ["Fourier","Chebyshev","Compact FD","FV","CG","DG"]
    tracks = []
    for i in range(6):
        _,t,x,h = table[table[:,0]==i+1].reshape(46,-1,4).transpose(2,0,1)
        assert np.allclose(t[:,0],np.arange(46)/5)
        assert np.min(np.diff(x[0]))>=0 and -.4<h.min()<0 and h.max()<1.94
        tracks.append((x[0],h))

    def stack(ax,j):
        for i,(x,h) in enumerate(tracks):
            base = (5-i)*2.7
            ax.axhline(base,color=hs.MIST,lw=.65)
            style = hs.series(i)
            colour = style["color"]
            if i==3:
                # The cell averages occupy the full cells, including the last half-cell.
                edge = np.r_[x-(x[1]-x[0])/2,20.]
                ax.stairs(base+h[j],edge,baseline=base,fill=True,color=colour,alpha=.14,lw=0)
                ax.stairs(base+h[j],edge,baseline=None,color=colour,lw=1.15)
            else:
                # DG traces remain separate at the common endpoints.
                blocks = range(0,len(x),4) if i==5 else (0,)
                for e in blocks:
                    sel = slice(e,e+4) if i==5 else slice(None)
                    ax.fill_between(x[sel],base,base+h[j,sel],color=colour,alpha=.14,lw=0)
                    ax.plot(x[sel],base+h[j,sel],color=colour,ls=style["linestyle"],lw=1.1)
            if i:
                # In the clustered grid, mark only distinct sites at this scale.
                marks = []
                for k, xx in enumerate(x):
                    if xx>=8.2 and (not marks or xx-x[marks[-1]]>.46):
                        marks.append(k)
                ax.plot(x[marks],base+h[j,marks],**(style|{"linestyle":"none"}),ms=2.4,mew=.68)
        ax.set(xlim=(7.8,20.31), ylim=(-.58,15.78), xticks=[8,14,20],
               yticks=np.arange(5,-1,-1)*2.7, yticklabels=names)
        ax.tick_params(axis="y",labelsize=8.6,length=0)
    def label(j):
        return f"t = {t[j,0]:.1f}"
    key="six_grids"
    fig,axes=plt.subplots(1,3,sharey=True,figsize=(hs.WIDTH,3.51),layout="none")
    fig.subplots_adjust(left=.166,right=.967,top=.887,bottom=.16,wspace=.16)
    for ax,j in zip(axes,(0,30,45)):
        stack(ax,j)
        ax.set_title(label(j),loc="center",pad=5)
    fig.text(.57,.027,"Position in the flume",ha="center")
    drawing(fig,key,"The same small Serre pulse approaches the wall and returns in six computations. Each row has its own zero and the same vertical scale.")

    fig,ax=plt.subplots(figsize=(hs.WIDTH,3.4),dpi=150,layout="none")
    fig.subplots_adjust(left=.166,right=.957,top=.83,bottom=.157)
    fig.patch.set_facecolor(hs.PAPER)
    fig.text(.166,.922,"One Serre pulse on six grids",va="center",color=hs.NAVY,fontsize=11)
    stamp(fig,label(0))
    frames=[]
    for j in range(46):
        ax.clear()
        ax.set_facecolor(hs.PAPER)
        stack(ax,j)
        ax.set_xlabel("Position in the flume")
        fig.texts[-1].set_text(label(j))
        check(fig,key,canvas=True)
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    encode(key,frames)


def breaking():
    t, x, depth, free, eddy, roller, νe, νr = (
        data("breaking_surf").reshape(51, -1, 8).transpose(2, 0, 1))
    x, t, d = x[0], t[:, 0], depth[0]
    times, cases, start, place, peaks, losses = (
        data("breaking_criteria").reshape(5, 51, 6).transpose(2, 0, 1))
    assert np.allclose(times, t) and np.all(cases[:, 0] == np.arange(1, 6))
    assert np.allclose(peaks[[0, 1, 4]], np.max([free, eddy, roller], axis=2))
    assert νe.max() > νr.max() > 0 and start[1, 0] == start[4, 0]
    assert place[3, 0] < 6 < place[1, 0] < place[2, 0]

    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.38))
    water(ax, x, free[0], -d)
    ax.fill_between(x, -.45, -d, color=hs.SAND, lw=0)
    ax.plot(x, -d, color=hs.OCHRE, lw=1.6, label="Bed")
    ax.axhline(0, color=hs.SLATE, lw=.9, ls=":", label="Still level")
    ax.axvline(6, color=hs.WINE, lw=1.2, ls="--", label="Gauge")
    ax.set(xlim=(0, 10), xticks=range(0, 11, 2), ylim=(-.45, .2),
           yticks=[-.4, -.2, 0, .16], xlabel="Position (m)",
           ylabel="Height above still water (m)")
    legend(ax, 3)
    drawing(fig, "breaking_depth", "A pulse starts at 2 m and travels towards the gauge at 6 m. The still depth falls from 40 to 14 cm.")

    # Each row follows one computation across the three panels.
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(hs.WIDTH, 2.32))
    labels = ["Control", "Slope or rise", "Rise alone", "Crest proxy", "Roller"]
    colours = [0, 2, 3, 4, 1]
    axes[0].set(yticks=range(5), yticklabels=labels, ylim=(4.5, -.5))
    axes[0].axvline(6, color=hs.SLATE, ls=":", lw=1)
    for ax, column, title, ticks, limits in zip(
            axes, (place[:, 0], start[:, 0], losses[:, -1]),
            ("First cell (m)", "First time (s)", "Energy lost (%)"),
            ([5, 6, 7], [1.5, 1.8, 2.1], [0, 5, 10]),
            ((4.8, 7.4), (1.4, 2.24), (-.5, 10.7)), strict=True):
        for i, val in enumerate(column):
            ax.axhline(i, color=hs.MIST, lw=.6, zorder=0)
            if np.isfinite(val):
                ax.plot(val, i, **hs.series(colours[i]), ms=5, mew=1.25)
        ax.set(xlim=limits, xticks=ticks, xlabel=title)
        ax.tick_params(axis="y", length=0)
    drawing(fig, "breaking_criteria", "Only the crest proxy starts before the gauge at 6 m. The control has no onset. With the same first flag, the roller loses less energy than the eddy closure.")

    # Each gauge lies halfway between its neighbouring cell centres.
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(hs.WIDTH, 2.42), layout="none")
    fig.subplots_adjust(left=.13, right=.98, top=.72, bottom=.22, wspace=.14)
    for ax, gauge in zip(axes, (6, 7.25), strict=True):
        i = np.searchsorted(x, gauge)
        assert np.isclose((x[i-1] + x[i]) / 2, gauge)
        ax.axvline(start[1, 0], color=hs.SLATE, ls=":", lw=1)
        for series, values, label in ((0, free, "Control"), (1, roller, "Roller"),
                                      (2, eddy, "Eddy viscosity")):
            level = (values[:, i-1] + values[:, i]) / 2
            curve(ax, series, t, level, label, lw=1.35)
        ax.set(xlim=(1.3, 2.5), xticks=[1.4, 1.7, 2, 2.3], ylim=(-.012, .235),
               yticks=[0, .1, .2], title=f"Gauge at {gauge} m")
    axes[0].set_ylabel("Elevation (m)")
    fig.supxlabel("Time (s)", fontsize=10, y=.005)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center",
               ncol=3, borderaxespad=0)
    drawing(fig, "breaking_gauges", "The dotted line marks the first sampled slope or rise flag. At 6 m the three gauge traces almost coincide. At 7.25 m the undamped crest is higher.")

    # Use a common vertical scale at every instant, including the frames
    # before the two closures first act. The lower scale is in centimetres.
    delta = 100 * (np.stack((roller, eddy)) - free)
    lower, upper = np.floor(delta.min()), np.ceil(delta.max())
    assert free.min() > -.04 and free.max() < .24

    def profile(top, bottom, j):
        for ax in (top, bottom):
            ax.axvline(6, color=hs.SLATE, lw=.8, ls=":")
            ax.set(xlim=(3, 9), xticks=[3, 6, 9])
        top.fill_between(x, 0, free[j], color=hs.NAVY, alpha=.10, lw=0)
        curve(top, 0, x, free[j], None)
        curve(top, 1, x, roller[j], None, lw=1.45)
        curve(top, 2, x, eddy[j], None, lw=1.55)
        top.set(ylim=(-.04, .24), yticks=[0, .1, .2])
        curve(bottom, 0, x, np.zeros_like(x), "Control", lw=.95)
        curve(bottom, 1, x, delta[0, j], "Roller", lw=1.45)
        curve(bottom, 2, x, delta[1, j], "Eddy viscosity", lw=1.55)
        bottom.set(ylim=(lower - .35, upper + .35), yticks=[lower, 0, upper])

    paired("breaking_surf", "The wave passes the gauge at 6 m. The lower row shows the elevation relative to the control, with a greater crest reduction for eddy viscosity.",
           range(15, 51), (29, 40, 50), profile, lambda j: f"Time {t[j]:.2f} s",
           "Position (m)", ("Elevation (m)", "Change (cm)"))


if __name__ == "__main__":
    wall()
    digits()
    equation()
    front()
    oblique()
    discretizations()
    breaking()
