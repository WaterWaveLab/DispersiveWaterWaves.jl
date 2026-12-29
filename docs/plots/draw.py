# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import docs, hs, np, plt, save, curve
import csv
import json
import sys

numbers = {}


def data(key):
    return np.genfromtxt(docs/'data'/(key+'.csv'), delimiter=',', skip_header=2)


def table(name, header, rows, digits=None):
    numbers[name] = dict(header=header, rows=rows, digits=digits or [0]*len(header))


def power(x):
    return f'{x:.2g}' if x >= .001 else f'{x:.1e}'.replace('e-0', 'e-')


def wall():
    z = data('reflection')
    x = np.linspace(-30, 0, z.shape[1]-1)
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.55), width_ratios=(1.35, 1), layout='constrained')
    for i, (t, label) in enumerate([(1, '1 s'), (2.5, '2.5 s'), (4.05, '4.05 s'), (6.5, '6.5 s')]):
        row = z[np.argmin(abs(z[:, 0]-t)), 1:]
        style = hs.series(i)
        style.pop('marker', None)
        a.plot(x+40, row, color=style['color'], ls=style['linestyle'], lw=1.4, label=label)
    a.axvspan(40, 40.55, color=hs.SLATE, lw=0)
    a.set(xlim=(24, 40.55), ylim=(-.17, 1.25), xlabel='Position  $x$ (m)', ylabel='Elevation  $η$ (m)', xticks=[25, 30, 35, 40])
    a.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=4, fontsize=9)
    t, u, v = data('at_wall').T
    b.plot(t, v, color=hs.WINE, ls='--', lw=1.4, label='$β=0$')
    b.plot(t, u, color=hs.NAVY, lw=1.4, label='$β=2/15$')
    b.axhline(1, color=hs.SLATE, lw=.8, ls=':')
    b.set(xlim=(2, 6), ylim=(-.17, 1.25), xlabel='Time  $t$ (s)', ylabel='Elevation at the wall (m)')
    b.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=2, fontsize=9)
    save(f, 'wall', 'A solitary wave half as high as the water is deep comes to a wall and climbs to more than twice its height before it returns.')


def runup():
    z, e, low = data('wall'), data('published_wall'), data('third_order')
    f, (ax, by) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained')
    s = np.linspace(0, .5, 200)
    checked = data('climb_euler')
    e = np.vstack((checked[:, :2], e[e[:, 0] > .525, :2]))
    formula, = ax.plot(s, 2+s/2+.75*s**2, color=hs.SLATE, ls=':', lw=2, zorder=4)
    full, = ax.plot(e[:, 0], e[:, 1]/e[:, 0], ls='-', lw=1, color=hs.TEAL, marker='D', ms=5, mew=1.3, fillstyle='none')
    lines = [full]
    for β, colour, marker in [(0, hs.WINE, 's'), (2/15, hs.NAVY, 'o')]:
        w = z[abs(z[:, 0]-β) < 1e-9]
        lines += ax.plot(w[:, 1], w[:, 2]/w[:, 1], color=colour, marker=marker, fillstyle='none', ms=4.5, lw=1.2)
        w, t = low[abs(low[:, 0]-β) < 1e-9], np.linspace(0, .15, 50)
        by.plot(t, 3/4-15*β/8+t*(135*β**2/32-51*β/4-3/8-27/8*np.log(2)), color=colour, ls='--', lw=1.1)
        by.plot(w[:, 1], w[:, 2], ls='', color=colour, marker=marker, fillstyle='none', ms=4.5, mew=1.2)
    ax.set(xlabel='Height over depth  $a/d$', ylabel='Highest climb over $a$', xlim=(0, .74), ylim=(1.95, 3.45))
    by.set(xlabel='Height over depth  $a/d$', ylabel='Remainder over  $α^3$', xlim=(-.006, .31), ylim=(-.2, .8))
    f.legend(lines+[formula], ['Euler', '$β=0$', '$β=2/15$', 'Three terms (left)'], loc='outside upper center', ncols=4)
    for β, key in [(0, 'third_classical'), (2/15, 'third_improved')]:
        numbers[key] = dict(value=low[abs(low[:, 0]-β) < 1e-9][0, 2], digits=4)
        numbers[key+'_line'] = dict(value=3/4-15*β/8+.0125*(135*β**2/32-51*β/4-3/8-27/8*np.log(2)), digits=4)
    save(f, 'runup', 'How many times its own height a solitary wave climbs at a wall, and what the climb adds to its first two terms.')


def plain(i):
    style = hs.series(i)
    return dict(color=style['color'], ls=style['linestyle'], lw=1.4)


# One look for each set of equations in the whole book.
CLASSICAL = dict(color=hs.WINE, ls='--', lw=1.4)
IMPROVED = dict(color=hs.NAVY, ls='-', lw=1.4)
FULL = dict(ls='', color=hs.TEAL, marker='D', ms=4.5, mew=1.2, fillstyle='none')


def column():
    f, ax = plt.subplots(figsize=(hs.WIDTH, 2.3), layout='constrained')
    x = np.linspace(0, 10, 500)
    surface = lambda x: .55/np.cosh(.75*(x-5.4))**2
    ax.fill_between(x, -1, surface(x), color='#E3EEF0', lw=0)
    ax.plot(x, surface(x), color=hs.NAVY, lw=1.6)
    ax.plot([0, 10], [0, 0], color=hs.SLATE, lw=.9, ls=':')
    ax.fill_between([0, 10], -1.09, -1, color=hs.SLATE, lw=0)
    arrow = lambda a, b, c=hs.INK, two=False: ax.annotate('', b, a, arrowprops=dict(
        arrowstyle='<|-|>' if two else '-|>', color=c, lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=8))
    for z in (-.9, -.6, -.3, 0):
        arrow((3.45, z), (4.35, z), hs.WINE)
    arrow((3.45, .09), (4.35, .09), hs.WINE)
    ax.text(3.3, -.45, '$u(x,t)$', color=hs.WINE, ha='right', va='center')
    top = surface(6.9)
    for part in (.2, .4, .6, .8, 1):
        z = -1+part*(1+top)
        arrow((6.9, z-.17*part), (6.9, z), hs.TEAL)
    ax.text(7.35, -.45, '$w=-(z+d)\\,u_x$', color=hs.TEAL, ha='left', va='center')
    arrow((.55, -1), (.55, 0), two=True)
    ax.text(.7, -.5, '$d$', va='center')
    arrow((5.4, -1), (5.4, surface(5.4)), two=True)
    ax.text(5.55, -.62, '$H$', va='center')
    arrow((9.3, -.02), (9.75, -.02), hs.INK)
    ax.text(9.3, .1, '$x$', va='bottom')
    ax.text(1.6, .1, 'still water, $z=0$', color=hs.SLATE, va='bottom', fontsize=9)
    ax.text(1.6, -.93, 'bed, $z=-d$', color=hs.SLATE, va='bottom', fontsize=9)
    ax.text(5.4, surface(5.4)+.07, '$z=η(x,t)$', color=hs.NAVY, ha='center', va='bottom')
    ax.set(xlim=(0, 10), ylim=(-1.09, .86))
    ax.axis('off')
    save(f, 'column', 'A column of water keeps one horizontal velocity from the bed to the surface. Its vertical velocity grows from nothing at the bed.')


def small_waves(s, β):
    return np.sqrt((1+β/2*s*s)/(1+(1/3+β/2)*s*s))


def speed():
    s = np.linspace(1e-3, 4, 800)
    full = np.sqrt(np.tanh(s)/s)
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.5), layout='constrained')
    a.plot(s, 0*s+1, color=hs.SLATE, ls=':', lw=1.4, label='Hydrostatic')
    a.plot(s, small_waves(s, 0), **CLASSICAL, label='$β=0$')
    a.plot(s, small_waves(s, 2/15), **IMPROVED, label='$β=2/15$')
    a.plot(s[40::80], full[40::80], **FULL, label='Full equations')
    a.set(xlim=(0, 4), ylim=(.4, 1.05), xlabel='Wavenumber times depth  $kd$', ylabel='Speed over  $\\sqrt{gd}$')
    b.semilogy(s, 100*abs(1/full-1), color=hs.SLATE, ls=':', lw=1.4)
    b.semilogy(s, 100*abs(small_waves(s, 0)/full-1), **CLASSICAL)
    b.semilogy(s, 100*abs(small_waves(s, 2/15)/full-1), **IMPROVED)
    b.set(xlim=(0, 4), ylim=(1e-3, 100), xlabel='Wavenumber times depth  $kd$', ylabel='Error of the speed (per cent)')
    f.legend(*a.get_legend_handles_labels(), loc='outside upper center', ncol=4)
    save(f, 'speed', 'Speed of small waves. The improved equations stay within one per cent of the full ones up to more than twice the wavenumber.')
    error = lambda s, β: abs(small_waves(s, β)/np.sqrt(np.tanh(s)/s)-1)

    def limit(β):
        # The error grows with kd, so halving an interval finds where it reaches one per cent.
        low, high = .1, 4.
        while high-low > 1e-9:
            middle = (low+high)/2
            low, high = (middle, high) if error(middle, β) < .01 else (low, middle)
        return low

    numbers['kd_classical'] = dict(value=limit(0), digits=3)
    numbers['kd_improved'] = dict(value=limit(2/15), digits=3)


def family():
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.4), layout='constrained')
    a.axhline(.8332, color=hs.SLATE, ls=':', lw=1.1)
    a.text(-4.9, .71, 'Euler limit', color=hs.SLATE, fontsize=9)
    z = data('solitary_shapes')
    for i, label in enumerate(['0.3', '0.8', '1.2', '1.449']):
        a.plot(z[:, 0], z[:, i+1], **plain(i), label=label)
    a.set(xlim=(-5, 5), ylim=(-.05, 1.55), xlabel='Distance from the crest over  $d$', ylabel='Elevation over  $d$', title='Solitary waves')
    a.legend(loc='upper left', fontsize=9, handlelength=1.8)
    z = data('train_shapes')
    with (docs/'data'/'train_shapes.csv').open() as source:
        reached = float(source.readlines()[1].split()[-1])
    numbers['reached'] = dict(value=reached, digits=5)
    for i, part in enumerate((.2,.6,.999)):
        label = f'{part*reached:.3f}'
        b.plot(z[:, 0], z[:, i+1], **plain(i), label=label)
    b.set(xlim=(0, 16), ylim=(-.3, 1.42), xlabel='Distance over  $d$', xticks=[0, 4, 8, 12, 16], title='Trains of length $8d$')
    b.legend(loc='upper center', fontsize=9, handlelength=1.8)
    save(f, 'family', 'Exact waves for β = 2/15. Both families end with a wave whose crest is a corner.')
    slope = lambda β: np.sqrt(2/3/β)*(1-1/np.sqrt(1+2/3/β))
    numbers['corner'] = dict(value=2*np.degrees(np.arctan(1/slope(2/15))), digits=1)
    numbers['highest'] = dict(value=np.sqrt(1+5)-1, digits=3)


def grid():
    z = data('grid')
    f, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.3), sharey=True, layout='constrained')
    for ax, β, title in zip(axes, (0, 2/15), ('$β=0$', '$β=2/15$')):
        for i, a in enumerate((.1, .5, 1.2)):
            w = z[(abs(z[:, 0]-β) < 1e-9) & (abs(z[:, 1]-a) < 1e-9) & np.isfinite(z[:, 3])]
            ax.semilogy(w[:, 2], w[:, 3], **hs.series(i), ms=4, mew=1, lw=1.2, label=f'$a={a}d$')
        ax.set(xlabel='Distance of the points over  $d$', title=title, xlim=(0, 1.03), ylim=(1e-13, 1))
    axes[0].set_ylabel('Error over the height')
    f.legend(*axes[0].get_legend_handles_labels(), loc='outside upper center', ncol=3)
    save(f, 'grid', 'Error of a solitary wave after a run over ten times √(d/a) depths. Higher waves and the improved equations need closer points.')


def bore():
    z = data('bore_profile')
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.6), width_ratios=(1.5, 1), layout='constrained')
    a.plot(z[:, 0], z[:, 1], color=hs.SLATE, ls=':', lw=1.4, label='$t=0$')
    a.plot(z[:, 0], z[:, 2], color=hs.WINE, ls='-', lw=1.2, label='50')
    a.plot(z[:, 0], z[:, 3], color=hs.NAVY, lw=1.2, label='200')
    a.set(xlim=(-30, 260), ylim=(-.02, .45), xlabel='Position over  $d$', ylabel='Elevation over  $d$')
    a.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=3, fontsize=9)
    z = data('bore')
    rows = []
    for i, D in enumerate((1.1, 1.2, 1.3, 1.4)):
        w = z[abs(z[:, 0]-D) < 1e-9]
        b.semilogx(w[:, 1], w[:, 2]/w[:, 4], **hs.series(i), ms=3.8, mew=1, lw=1.1, label=f'{D}')
        rows.append([D, w[0, 4]] + [w[np.argmin(abs(w[:, 1]-t)), 2] for t in (100, 300, 1000)])
    b.axhline(1, color=hs.SLATE, lw=.9, ls=':')
    b.set(xlim=(22, 1150), ylim=(.65, 1.07), xlabel='Time over  $\\sqrt{d/g}$', ylabel='First crest over the formula',
          xticks=[30, 100, 300, 1000], xticklabels=['30', '100', '300', '1000'])
    b.minorticks_off()
    b.legend(loc='lower right', fontsize=9, title='Depth ratio', title_fontsize=9)
    save(f, 'bore', 'A step of the level breaks into waves. The first crest approaches the published height, and passes it a little behind the three higher steps.')
    table('bore', ['Depth behind', 'Formula', 't = 100', 't = 300', 't = 1000'], rows, [1, 4, 4, 4, 4])


def profiles():
    f, ax = plt.subplots(figsize=(hs.WIDTH, 2.12), layout='constrained')
    for i, row in enumerate(data('profiles')):
        ax.plot(np.linspace(80, 120, len(row)-1), row[1:], **plain(i), label=f'{row[0]:g} s')
    ax.set(xlim=(80, 120), ylim=(-.01, .33), xlabel='Position  $x$ (m)', ylabel='Elevation  $η$ (m)')
    ax.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=3)
    save(f, 'profiles', 'The taller crest moves to the right. The two waves form a single peak near nine seconds and separate again.')


def overtaking():
    z = data('overtaking_field')
    y = np.linspace(-45, 45, z.shape[1]-1)
    f, (ax, wake) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.7), width_ratios=(1.15, 1), layout='constrained')
    row = z[z[:, 0] == 208][0, 1:]
    wake.plot(y, 1000*row, color=hs.WINE, lw=1.4)
    wake.axhline(0, color=hs.SLATE, lw=.7, ls=':')
    wake.set(xlim=(-45, -24), ylim=(-.8, .45), xticks=[-45, -40, -35, -30, -25],
             xlabel='Moving position over  $d$', ylabel='Elevation in thousandths of  $d$', title='Wake at  $t=208$')
    y = y[::2]
    for row in z[::5][::-1]:
        t, η = row[0], row[1::2]
        ax.fill_between(y, t, t+105*η, color='white', lw=0, zorder=2000-t)
        ax.plot(y, t+105*η, color=hs.NAVY, lw=.9, zorder=2000-t)
    ax.set(xlim=(-45, 45), ylim=(-4, 318), xlabel='Moving position over  $d$', title='Two crests travelling right', ylabel='Time over  $\\sqrt{d/g}$', yticks=[0, 50, 100, 150, 200, 250])
    save(f, 'overtaking', 'A wave of height 0.5 catches a wave of height 0.1 and passes it. The enlarged profile at time 208 shows a small crest and trough in the wake.')
    rows = []
    for β, before, shift, after in data('overtaking'):
        rows.append(['0' if β == 0 else '2/15', before, after, shift])
    table('overtaking', ['β', 'Height before', 'after', 'Shift of the crest'], rows, [0, 1, 4, 2])
    rows = [['0' if row[0] == 0 else '2/15', f'{row[1]:.1f}, {row[2]:.1f}', *row[3:]] for row in data('meeting')]
    table('meeting', ['β', 'Heights', 'Highest', 'by the law', 'Lag, higher', 'by the law', 'Lag, lower', 'by the law'], rows, [0, 0, 4, 4, 3, 3, 3, 3])


def limits():
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.7), width_ratios=(1, 1.25), layout='constrained')
    x = np.linspace(0, 6, 400)
    full = {row[0]: row[1:] for row in data('full_profiles')}
    a.plot(np.arange(0, 6.1, .5), full[.5][:13], **FULL, label='Full equations')
    κ = np.sqrt(3*.5/4/1.5)
    a.plot(x, .5/np.cosh(κ*x)**2, **CLASSICAL, label='$β=0$')
    z = data('half_depth')
    a.plot(z[:, 0], z[:, 1], **IMPROVED, label='$β=2/15$')
    a.set(xlim=(-.1, 6.15), ylim=(-.01, .53), xlabel='Distance from the crest over  $d$', ylabel='Elevation over  $d$')
    z, w, e = data('limits'), data('wall'), data('published_wall')
    for β, style in ((0, CLASSICAL), (2/15, IMPROVED)):
        q = z[abs(z[:, 0]-β) < 1e-9]
        line = dict(color=style['color'], ls=style['ls'], lw=1.2, ms=3.8, fillstyle='none')
        b.plot(q[:, 1], 100*q[:, 5], marker='o', **line)
        v = w[abs(w[:, 0]-β) < 1e-9]
        climb = np.array([v[np.argmin(abs(v[:, 1]-h)), 2] for h in e[:, 0]])
        b.plot(e[:, 0], 100*(climb/e[:, 1]-1), marker='s', **line)
    b.plot(q[:, 1], 100*q[:, 2], color=hs.SLATE, ls=':', lw=1.3)
    b.axhline(0, color=hs.SLATE, lw=.6)
    b.text(.47, 21.5, 'momentum', ha='right', fontsize=9)
    b.text(.42, -24, 'climb at a wall', ha='right', fontsize=9)
    b.text(.815, 5.5, 'speed', ha='left', va='center', fontsize=9, color=hs.SLATE)
    b.set(xlim=(0, .93), ylim=(-38, 46), xlabel='Height over depth  $a/d$', ylabel='Difference (per cent)')
    f.legend(*a.get_legend_handles_labels(), loc='outside upper center', ncol=3)
    save(f, 'limits', 'Solitary waves of the two sets of equations beside those of the full ones. The improved equations carry nearly the right momentum but climb less at a wall.')
    pick = lambda t, β, h: t[(abs(t[:, 0]-β) < 1e-9) & (abs(t[:, 1]-h) < 1e-9)][0]
    rows = []
    for h in (.1, .2, .3, .5, .7):
        row = [h]
        c = e[abs(e[:, 0]-h) < 1e-9][0, 1]
        row.append(100*pick(z, 0, h)[2])
        row += [100*pick(z, β, h)[3] for β in (0, 2/15)]
        row += [100*pick(z, β, h)[5] for β in (0, 2/15)]
        row += [100*(pick(w, β, h)[2]/c-1) for β in (0, 2/15)]
        rows.append(row)
    for key, j in [('widthOld',2), ('widthNew',3), ('momentumOld',4), ('momentumNew',5)]:
        numbers[key] = dict(value=rows[3][j], digits=1)
    table('limits', ['a/d', 'Both speeds', 'Width, β = 0', '2/15', 'Momentum, β = 0', '2/15', 'Climb, β = 0', '2/15'], rows, [1, 2, 1, 1, 1, 1, 1, 1])
    rows = [[f'{h:.1f}', c, round(2*h+h**2/2+.75*h**3+1e-12, 4), *(pick(w, β, h)[2] for β in (0, 2/15))] for h, c, _ in e if round(20*h) % 2 == 0]
    table('climbs', ['Height a/d', 'Full equations', 'Three terms', 'β = 0', 'β = 2/15'], rows, [0, 4, 4, 4, 4])


def tables():
    z = data('limits_trains')
    rows = []
    for length in (4, 6, 10, 20, 40):
        row = [length]
        for beta in (0, 2/15):
            q = z[(z[:, 1] == length) & (abs(z[:, 0]-beta) < 1e-9)]
            row += [100*max(abs(q[q[:, 2] <= h, 3])) for h in (50, 70)]
            row.append(100*max(abs(q[:, 4])))
        rows.append(row)
    table('trains', ['λ/d', 'Speed 50%', 'Speed 70%', 'Crest 90%', 'Speed 50%', 'Speed 70%', 'Crest 90%'], rows, [0]+[2]*6)
    rows = []
    z = data('passes')
    for n in (65, 257, 1025, 4097):
        few = [int(z[(z[:, 0] == n) & (z[:, 1] == a)][0, 2]) for a in (.1, .5, 1.2)]
        many = int(z[(z[:, 0] == n) & (z[:, 1] == .5)][0, 3])
        rows.append([n, *few, str(many) if many < 212 else 'over 212'])
    table('passes', ['Points', 'a = 0.1', 'a = 0.5', 'a = 1.2', 'Without it, a = 0.5'], rows)
    z = {(int(r[0]), r[1]): r[2:] for r in data('passes_wgn')}
    count = lambda n: str(int(n)) if n < 212 else 'over 212'
    table('passes_wgn', ['Points', 'a = 0.1', 'a = 0.5', 'Without it, a = 0.1', 'Without it, a = 0.5'],
          [[n, *(int(z[n, a][0]) for a in (.1, .5)), *(count(z[n, a][1]) for a in (.1, .5))] for n in (65, 257, 1025, 4097)])
    rows = [[f'1e{round(np.log10(r[0]))}', int(r[1]), power(abs(r[5])), power(r[6])] for r in data('drift') if round(-np.log10(r[0])) in (4, 6, 8, 10)]
    table('drift', ['rtol', 'Calls', 'Change of the energy', 'Error of the surface'], rows)
    with open(docs/'data'/'methods.csv') as g:
        lines = list(csv.reader(g))[2:]
    waves = list(dict.fromkeys(line[0] for line in lines))
    cell = {(w, m): line for line in lines for w, m in [line[:2]]}
    def call(w, m, j):
        if (w, m) not in cell:
            return '–'
        n = round(float(cell[w, m][j]))
        return str(n) if n < 10000 else f'{n:,}'

    plain, high = 'LawsonDP54()', 'LawsonVerner(8)'
    extra = 'GeneralizedLawson(LawsonDP54(), 1)'
    rows = [[w, call(w, plain, 4), call(w, 'ETDRK43()', 4), call(w, 'Linear part not exact', 4),
             call(w, plain, 5), call(w, high, 5)] for w in waves]
    for row in rows:
        wave = row[0]
        leader = {'Long sea': ('Verner', high), 'Damped sea': ('Generalised', extra)}.get(wave)
        row.insert(4, '' if leader is None else f'{leader[0]} {call(wave, leader[1], 4)}')
    table('methods', ['Wave', 'Lawson', 'ETDRK43', 'Unsplit', 'Fewer calls', 'Lawson, 10⁻⁹', 'Verner, 10⁻⁹'], rows)
    for key, wave, method in [('longCalls','Long sea',high), ('dampedCalls','Damped sea',extra)]:
        numbers[key] = dict(value=int(call(wave, method, 4)), digits=0)
    rows = [[a, ratio, bound, factor, int(few), int(many), power(err)]
            for a, ratio, bound, factor, few, many, err in data('inverse')]
    table('inverse', ['a/d', 'Depth ratio', 'Bound', 'Factor', 'With 1/H', 'Without', 'Error'], rows,
          [1,3,4,4,0,0,0])
    rows = [[a,c,power(err),power(level),power(flow)] for a,c,err,level,flow in data('quadrature')]
    table('quadrature', ['a/d', 'Speed', 'Integrals', 'Level', 'Inertia'], rows, [1,6,0,0,0])
    with (docs/'data'/'tests.csv').open() as g:
        for key, x in list(csv.reader(g))[2:]:
            value = float(x)
            if value < .001:
                value = f'{value:.3e}'
            digits = 0 if key == 'mesh' else 2 if key.startswith('slow') else 5
            numbers[key] = dict(value=value, digits=digits)
    for key, j in [('lateHigh',5), ('lateLow',7)]:
        row = data('meeting')[0]
        numbers[key] = dict(value=row[j]/np.sqrt(1+row[(j-3)//2]), digits=2)


# The errors of all equations on sixteen waves. One colour stands for one step of the scale.
STEPS = [0, .01, .02, .05, .1, .2, .5, np.inf]
SHADES = ['#FBF9F4', '#DCE7E3', '#B9D7D1', '#83BDBB', '#4595A0', '#1F6A84', '#173F66']
KINDS = [('Without products', 1), ('One direction', 6), ('Products of two fields', 7), ('Every power of the elevation', 3)]


def matrix(ax, values, x, y, text, missing='×'):
    """Coloured cells of the size one with their values. Letters and cells keep their colours in every theme."""
    for i, row in enumerate(values):
        for j, v in enumerate(row):
            known = np.isfinite(v)
            step = np.searchsorted(STEPS, abs(v), side='right')-1 if known else 0
            ax.add_patch(plt.Rectangle((x[j]-.5, y[i]-.5), 1, 1, lw=.8, ec='#FEFEFE', fc=SHADES[step] if known else '#F1EBDC'))
            ax.text(x[j], y[i]+.03, text(v) if known else missing, ha='center', va='center', fontsize=8, color='#FEFEFE' if step > 3 else '#1D1D1D',
                    weight='bold' if known and abs(v) == np.nanmin(np.abs(np.array(values)[:, j])) else 'normal')


def rows_of(kinds):
    y, heads, at = [], [], 0.
    for name, n in kinds:
        heads.append((at, name))
        y += [at+1+k for k in range(n)]
        at += n+1.15
    return y, heads


def scale(f, ax, y, left, unit=1.45):
    """The steps of the colours, below the cells."""
    for k, shade in enumerate(SHADES):
        ax.add_patch(plt.Rectangle((left+k*unit, y), unit, .62, lw=.8, ec='#FEFEFE', fc=shade))
        if k:
            ax.text(left+k*unit, y+.8, f'{100*STEPS[k]:g}', ha='center', va='top', fontsize=8)
    ax.text(left-.25, y+.31, 'Error in per cent', ha='right', va='center', fontsize=8.5)


def humps():
    with open(docs/'data'/'humps.csv') as g:
        lines = list(csv.reader(g))[2:]
    waves = {line[0]: [float(v) for v in line[1:4]] for line in lines}
    names = list(dict.fromkeys(line[4] for line in lines))
    error = {(line[4], line[0]): float(line[5]) if abs(float(line[5])-float(line[6])) < .01*float(line[5]) else np.nan for line in lines}
    order = sorted(waves, key=lambda w: (w[1] == '−', round(waves[w][0]*waves[w][1]**2, 3), waves[w][0]))
    x, at, former = [], 0., None
    for w in order:
        kind = (w[1], round(waves[w][0]*waves[w][1]**2, 3))
        at += 1 if former in (None, kind) else 1.9 if former[0] != w[1] else 1.3
        x.append(at)
        former = kind
    y, heads = rows_of(KINDS)
    values = [[error[name, w] for w in order] for name in names]
    f, ax = plt.subplots(figsize=(hs.WIDTH, 4.75), layout='constrained')
    matrix(ax, values, x, y, lambda v: f'{100*v:.1f}' if v < .0995 else f'{100*v:.0f}')
    for name, v in zip(names, y):
        ax.text(.3, v, name, ha='right', va='center', fontsize=9)
    for v, name in heads:
        ax.text(-5.6, v+.08, name, ha='left', va='center', fontsize=8.5, color=hs.SLATE, style='italic')
    top = -3.6
    for sign, title in (('+', 'Humps'), ('−', 'Troughs')):
        place = [a for a, w in zip(x, order) if w[1] == sign]
        ax.text(np.mean(place), top, title, ha='center', va='center')
    for k, title in enumerate(('Ursell number', 'Height  $a/d$', 'Length  $λ/d$')):
        ax.text(.3, top+.95+.85*k, title, ha='right', va='center', fontsize=8.5)
    for a, w in zip(x, order):
        height, length, _ = waves[w]
        ax.text(a, top+1.8, f'{height:g}', ha='center', va='center', fontsize=8)
        ax.text(a, top+2.65, f'{length:.1f}', ha='center', va='center', fontsize=8)
    for sign in '+−':
        for number in (.2, 1, 5, 20):
            place = [a for a, w in zip(x, order) if w[1] == sign and abs(waves[w][0]*waves[w][1]**2-number) < 1e-6*number+1e-9]
            if place:
                ax.text(np.mean(place), top+.95, f'{number:g}', ha='center', va='center', fontsize=8.5)
    scale(f, ax, y[-1]+1, 3)
    ax.set(xlim=(-5.7, x[-1]+.6), ylim=(y[-1]+2.6, top-.6))
    ax.axis('off')
    save(f, 'humps', 'Errors of seventeen theories for sixteen waves. The Serre equations with β = 2/15 and those of Whitham, Green and Naghdi have the lightest rows.')


def quoted(key):
    """The lines of a file whose first field is a name."""
    with open(docs/'data'/(key+'.csv')) as g:
        return [[line[0], *map(float, line[1:])] for line in list(csv.reader(g))[2:]]


# The short names of the equations in the numbers of the texts.
KEYS = {'KdV': 'kdv', 'KdV, full': 'kdvfull', 'BBM': 'bbm', 'Kawahara': 'kawahara', 'Whitham': 'whitham', 'Whitham, full': 'whithamfull',
        'Peregrine': 'peregrine', 'BBM–BBM': 'bbmbbm', 'Bona–Smith': 'bonasmith', 'Nwogu': 'nwogu', 'Beji–Nadaoka': 'bejinadaoka',
        'Dinvay': 'dinvay', 'Hur–Pandey': 'hurpandey', 'Serre, β = 0': 'serre', 'Serre, β = 2/15': 'improved', 'Whitham–Green–Naghdi': 'wgn'}


def steady():
    speed = {(n, a): v for n, a, *v in quoted('ladder')}
    train = {(n, l): v for n, l, _, *v in quoted('ladder_trains')}
    limit = {n: v for n, *v in quoted('small_limits')}
    names = list(limit)
    heights, lengths = (.1, .3, .5), (4, 6, 10, 20, 40)
    values = [[speed[n, a][j] for j in (0, 1, 3) for a in heights] + [train[n, l][0] for l in lengths] for n in names]
    x = [1+k+.35*(k//3) for k in range(9)]
    x += [x[-1]+1.9+k for k in range(5)]
    y, heads = rows_of(KINDS[1:])
    f, ax = plt.subplots(figsize=(hs.WIDTH, 4.6), layout='constrained')
    text = lambda v: '0.0' if abs(v) < .0005 else (f'{100*v:.1f}' if abs(v) < .0995 else f'{100*v:.0f}').replace('-', '−')
    matrix(ax, values, x, y, text, missing='–')
    for name, v in zip(names, y):
        ax.text(-1.15, v, name, ha='right', va='center', fontsize=9)
        ax.text(-.25, v+.03, '∞' if np.isinf(limit[name][0]) else f'{limit[name][0]:.2f}', ha='center', va='center', fontsize=8)
    for v, name in heads:
        ax.text(-6.6, v+.08, name, ha='left', va='center', fontsize=8.5, color=hs.SLATE, style='italic')
    top = -3.6
    ax.text(np.mean(x[:9]), top, 'Solitary waves', ha='center', va='center')
    ax.text(np.mean(x[9:]), top, 'Trains', ha='center', va='center')
    ax.text(-.75, top, 'Small waves', ha='center', va='center')
    ax.text(-.4, top+.95, '1 per cent', ha='center', va='center', fontsize=8.5)
    ax.text(-.4, top+1.85, 'at  $kd$', ha='center', va='center', fontsize=8.5)
    for k, title in enumerate(('Speed', 'Width', 'Climb')):
        ax.text(np.mean(x[3*k:3*k+3]), top+.95, title, ha='center', va='center', fontsize=8.5)
        for a, v in zip(heights, x[3*k:]):
            ax.text(v, top+1.85, f'{a:g}', ha='center', va='center', fontsize=8)
    ax.text(np.mean(x[9:]), top+.95, 'Speed', ha='center', va='center', fontsize=8.5)
    for l, v in zip(lengths, x[9:]):
        ax.text(v, top+1.85, f'{l}', ha='center', va='center', fontsize=8)
    ax.text(np.mean(x[:9]), top+2.65, 'height  $a/d$', ha='center', va='center', fontsize=8.5)
    ax.text(np.mean(x[9:]), top+2.65, 'length  $λ/d$', ha='center', va='center', fontsize=8.5)
    scale(f, ax, y[-1]+1, 3)
    ax.set(xlim=(-6.7, x[-1]+.6), ylim=(y[-1]+2.6, top-.6))
    ax.axis('off')
    save(f, 'steady', 'Errors of sixteen theories for small waves, solitary waves, the climb at a wall and trains. The equations with every power of the elevation have the lightest rows.')
    for n, key in KEYS.items():
        if np.isfinite(limit[n][0]):
            numbers['kd_'+key] = dict(value=limit[n][0], digits=3)
    wave = {(line[4], line[0]): 100*float(line[5]) for line in list(csv.reader(open(docs/'data'/'humps.csv')))[2:]}
    for n, key in KEYS.items():
        numbers['hump_'+key] = dict(value=wave[n, 'F+'], digits=1)
        numbers['trough_'+key] = dict(value=wave[n, 'F−'], digits=1)
    cost = {n: v for n, *v in quoted('cost')}
    numbers['cost_boussinesq'] = dict(value=cost['Serre, β = 0'][1]/cost['Peregrine'][1], digits=0)
    numbers['cost_wgn'] = dict(value=cost['Whitham–Green–Naghdi'][1]/cost['Serre, β = 0'][1], digits=1)
    table('cost', ['Equation', 'Evaluations', 'Time of one', 'Time of the run'],
          [[n, int(calls), once, calls*once/cost['KdV'][0]] for n, (calls, once) in cost.items()], [0, 0, 1, 1])


# Where the remainder of the climb goes when the height goes to zero, for each equation.
FRACTIONS = {'Serre, β = 0': (3/4, '3/4'), 'Whitham–Green–Naghdi': (3/4, '3/4'), 'Serre, β = 2/15': (1/2, '1/2'), 'Hur–Pandey': (1/2, '1/2'),
             'BBM–BBM': (-1/4, '−1/4'), 'Dinvay': (-1/2, '−1/2'), 'Peregrine': (-1/2, '−1/2'), 'Nwogu': (-117/200, '−117/200'),
             'Beji–Nadaoka': (-7/10, '−7/10'), 'Bona–Smith': (-1, '−1')}


def climb():
    z = {}
    for n, a, v in quoted('climb_orders'):
        z.setdefault(n, []).append((a, v))
    f, ax = plt.subplots(figsize=(hs.WIDTH, 3.5), layout='constrained')
    colours = [hs.NAVY, hs.WINE, hs.TEAL, hs.OCHRE, hs.PLUM]
    ends = []
    for i, (n, (c, _)) in enumerate(FRACTIONS.items()):
        a, v = np.array([w for w in z[n] if w[0] < .06]).T
        ax.plot([0, *a], [c, *v], color=colours[i % 5], lw=1)
        ax.plot(a, v, ls='', marker='o', ms=4.5, color=colours[i % 5], mfc='#FEFEFE', mew=1.2, clip_on=False, zorder=4)
        ax.plot([0], [c], ls='', marker='s', ms=5, color=colours[i % 5], clip_on=False, zorder=5)
        ends.append((v[-1], n))
    ends = sorted(ends)
    place = [v for v, _ in ends]
    for _ in range(200):                                        # keep the names apart
        for j in range(1, len(place)):
            gap = .078-(place[j]-place[j-1])
            if gap > 0:
                place[j-1] -= gap/2
                place[j] += gap/2
    for (v, n), y in zip(ends, place):
        ax.annotate(n, (.0505, v), (.0525, y), va='center', fontsize=9, annotation_clip=False,
                    arrowprops=dict(arrowstyle='-', color=hs.SLATE, lw=.5, shrinkA=0, shrinkB=1))
    ax.set(xlim=(0, .05), ylim=(-1.06, .86), xlabel='Height over depth  $α=a/d$', ylabel='$(R/d-2α-α^2/2)\\,/\\,α^3$',
           yticks=[-1, -.7, -.5, -.25, 0, .5, .75], yticklabels=['−1', '−7/10', '−1/2', '−1/4', '0', '1/2', '3/4'])
    save(f, 'climb', 'What the climb at a wall adds to its first two terms, over the third power of the height. Each equation tends to a fraction of its own.')
    rows = []
    for n, (c, fraction) in FRACTIONS.items():
        (a, u), (b, v) = z[n][:2]
        rows.append([n, fraction, f'{c:.4f}'.replace('-', '−'), (b*u-a*v)/(b-a), u, dict(z[n])[.05]])
    table('climb_orders', ['Equation', 'Third number', 'or', 'Runs, carried to α = 0', 'α = 0.0125', 'α = 0.05'], rows, [0, 0, 0, 3, 3, 3])


def failures():
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), width_ratios=(1.45, 1), layout='constrained')
    for ax, key, title in ((a, 'D_minus', 'A short trough'), (b, 'H', 'A high hump')):
        z = data('hump_'+key)
        ax.plot(z[:, 0], z[:, 2], color=hs.MIST, lw=4.5, label='Full equations', solid_capstyle='round')
        ax.plot(z[:, 0], z[:, 3], color=hs.WINE, ls='--', lw=1.1, label='Korteweg–de Vries')
        ax.plot(z[:, 0], z[:, 4], color=hs.OCHRE, ls='-.', lw=1.1, label='Whitham')
        ax.plot(z[:, 0], z[:, 6], color=hs.NAVY, lw=1.1, label='Serre, $β=2/15$')
        ax.set(title=title, xlabel='Position over  $d$')
    a.set(xlim=(-50, 34), ylim=(-.105, .125), ylabel='Elevation over  $d$')
    b.set(xlim=(10, 34), ylim=(-.05, .9))
    f.legend(*a.get_legend_handles_labels(), loc='outside upper center', ncol=4)
    save(f, 'failures', 'A short trough and a high hump after twenty units of time. The Korteweg–de Vries equation fails on the first and the Whitham equation on the second.')


def ladder():
    head = (docs/'data'/'small_waves.csv').read_text().splitlines()[1].split(' speed over')[0]
    names, z = next(csv.reader([head])), data('small_waves')
    s = z[:, 0]
    exact = np.sqrt(np.tanh(s)/s)
    f, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3), sharey=True, layout='constrained')
    kinds = ((('KdV', 'Korteweg–de Vries', hs.WINE, '--'), ('BBM', 'BBM', hs.TEAL, '-.'),
              ('Kawahara', 'Kawahara', hs.OCHRE, ':')),
             (('Peregrine', 'Serre, $β=0$', hs.WINE, '--'), ('BBM–BBM', 'BBM–BBM', hs.TEAL, '-.'),
              ('Nwogu', 'Nwogu', hs.OCHRE, ':'), ('Beji–Nadaoka', 'Serre, $β=2/15$', hs.NAVY, '-')))
    for ax, kind, title in zip(axes, kinds, ('One direction', 'Both directions')):
        ax.plot(s, exact, color=hs.MIST, lw=4.5, solid_capstyle='round', label='Full equations' if ax is axes[0] else None)
        for key, label, colour, dash in kind:
            ax.plot(s, z[:, names.index(key)]*exact, color=colour, ls=dash, lw=1.3, label=label)
        ax.set(xlim=(0, 5), ylim=(0, 1.1), xlabel='Wavenumber times depth  $kd$')
        ax.legend(title=title, loc='lower left', bbox_to_anchor=(0, 1), ncol=2, fontsize=9, title_fontsize=10.5, alignment='left',
                  borderpad=0, handlelength=2.2)
    axes[0].set_ylabel('Speed over  $\\sqrt{gd}$')
    save(f, 'ladder', 'Speed of small waves in the equations for one direction and for both, beside that of the full equations.')


def front():
    z, shapes = data('front'), data('front_profiles')
    f, (a, b, c) = plt.subplots(1, 3, figsize=(hs.WIDTH, 2.5), width_ratios=(1, 1, 1), layout='constrained')
    for ax, first, title, times in ((a, 4, 'With dispersion', (0, 20, 60)), (b, 1, 'Without', (0, 8, 16))):
        for i, t in enumerate(times):
            ax.plot(shapes[:, 0], shapes[:, first+i], label=f'${t}$', **plain(i))
        ax.set(title=title, xlim=(-12, 12), ylim=(-.02, .4), xlabel='Position over  $d$', xticks=[-10, 0, 10])
        ax.legend(title='Time', loc='upper right', fontsize=8.5, title_fontsize=8.5, handlelength=1.6)
    a.set_ylabel('Elevation over  $d$')
    for i, n in enumerate((1025, 2049, 4097)):
        c.plot(z[:, 0], -z[:, 1+i], label=f'{n} points', **plain(2-i))
    c.set(title='Steepest slope', xlim=(0, 20), ylim=(0, .85), xlabel='Time over  $\\sqrt{d/g}$')
    c.legend(loc='upper left', fontsize=8.5, handlelength=1.6)
    save(f, 'front', 'A front of water with dispersion breaks into crests. Without dispersion it stays one front and becomes steeper until no grid can follow it.')


def tut_wall():
    z, checked, e = data('tut_wall'), data('climb_euler'), data('published_wall')
    e = np.vstack((checked[:, :2], e[(e[:, 0] > .525) & (e[:, 0] < .61), :2]))
    f, ax = plt.subplots(figsize=(4.7, 2.9), layout='constrained')
    a, ratio = np.r_[0, z[:, 0]], np.vstack((np.ones(z.shape[1]-1), z[:, 1:]/(2*z[:, :1])))
    ax.fill_between(a, ratio.min(axis=1), ratio.max(axis=1), color='#D5DDE8', lw=0, label='Five equations')
    for column in ratio.T:
        ax.plot(a, column, color=hs.NAVY, lw=.8)
    s = np.linspace(0, .6, 200)
    ax.plot(s, 1+s/4+3*s**2/8, color=hs.SLATE, ls=':', lw=1.8, label='Three terms')
    ax.plot(e[:, 0], e[:, 1]/(2*e[:, 0]), **FULL, label='The water')
    ax.add_patch(plt.Rectangle((.395, .98), .01, 3.65/3.2-.98, color=hs.WINE, lw=0, zorder=3))
    ax.text(.415, 1.015, 'the wall', color=hs.WINE, va='center')
    ax.set(xlim=(0, .62), ylim=(.98, 1.43), xlabel='Height of the wave over the depth', ylabel='Climb over twice the height')
    f.legend(*ax.get_legend_handles_labels(), loc='outside upper center', ncol=3)
    save(f, 'tut_wall', 'The climb of a solitary wave at a wall over twice its height. The water rises above the answers of all five equations.')


def tut_digits():
    # The crest is one metre high, so that an error in metres is also one over the height.
    z = data('tut_digits')
    steps, points = z[:12], z[(z[:, 1] == 1e-6)]
    points = points[np.argsort(points[:, 0])]
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.7), sharey=True, layout='constrained')
    look = dict(color=hs.NAVY, lw=1.4)
    a.loglog(steps[:, 1], steps[:, 2], color=hs.WINE, ls='--', lw=1.4, label='Energy')
    a.loglog(steps[:, 1], steps[:, 3], **look, label='Way back')
    b.loglog(points[:, 0], points[:, 3], **look)
    b.loglog(points[:, 0], points[:, 6], color=hs.OCHRE, ls='-.', lw=1.4, label='Shortest waves')
    a.loglog(steps[:, 1], steps[:, 4], **FULL, label='Surface')
    b.loglog(points[:, 0], points[:, 5], **FULL)
    for ax in (a, b):
        ax.axhline(3e-4, color=hs.SLATE, ls=':', lw=.9)
    a.text(1.4e-8, 4.5e-4, 'allowed', color=hs.SLATE, fontsize=9, ha='right', va='bottom')
    a.set(xlim=(6e-2, 5e-9), ylim=(1e-12, 5e-2), xlabel='Option  rtol', ylabel='Error over the height', title='257 points',
          xticks=[1e-2, 1e-4, 1e-6, 1e-8], yticks=[1e-2, 1e-5, 1e-8, 1e-11])
    b.set(xlim=(58, 575), xlabel='Points', title='rtol = $10^{-6}$', xticks=[65, 129, 257, 513], xticklabels=['65', '129', '257', '513'])
    a.minorticks_off()
    b.minorticks_off()
    handles = [h for ax in (a, b) for h in ax.get_legend_handles_labels()[0]]
    f.legend(handles, [h.get_label() for h in handles], loc='outside upper center', ncol=4)
    numbers['digits_loose'] = dict(value=1000*steps[steps[:, 1] == 1e-3][0, 4], digits=2)
    save(f, 'tut_digits', 'The way back follows the error of the time steps. It does not see the error that too few points leave.')


def tut_equation():
    z = data('tut_equation')
    p0, p1 = z[z[:, 0] == 0], z[z[:, 0] == 1]
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), width_ratios=(1.35, 1), layout='constrained')
    h_full, = a.plot(p0[:, 1], p0[:, 2], color=hs.MIST, lw=4.5, solid_capstyle='round', label='Full equations')
    h_kdv, = a.plot(p0[:, 1], p0[:, 3], color=hs.WINE, ls='--', lw=1.2, label='Korteweg–de Vries')
    h_wh, = a.plot(p0[:, 1], p0[:, 4], color=hs.OCHRE, ls='-.', lw=1.2, label='Whitham')
    h_best, = a.plot(p0[:, 1], p0[:, 5], color=hs.NAVY, ls='-', lw=1.25, label='WGN / Serre ($β=2/15$)')
    a.set(title='Short trough ($a/d = 0.1$, $λ/d = 1.4$)', xlabel='Position over  $d$', ylabel='Elevation over  $d$', xlim=(-18, 12), ylim=(-0.085, 0.085))
    b.plot(p1[:, 1], p1[:, 2], color=hs.MIST, lw=4.5, solid_capstyle='round')
    b.plot(p1[:, 1], p1[:, 4], color=hs.OCHRE, ls='-.', lw=1.2)
    b.plot(p1[:, 1], p1[:, 5], color=hs.NAVY, ls='-', lw=1.25)
    b.set(title='High hump ($a/d = 0.4$, $λ/d = 3.5$)', xlabel='Position over  $d$', xlim=(10, 34), ylim=(-0.05, 0.90))
    fig.legend([h_full, h_kdv, h_wh, h_best], ['Full equations', 'Korteweg–de Vries', 'Whitham', 'WGN / Serre ($β=2/15$)'], loc='outside upper center', ncol=4)
    hs.check_overlaps(fig)
    save(fig, 'tut_equation', 'A short trough and a high hump beside the matching right-going full equations. On the trough Korteweg-de Vries sends waves backwards; on the high hump Whitham rises into a spike.')


def tut_front():
    z = data('tut_front')
    p0, p1 = z[z[:, 0] == 0], z[z[:, 0] == 1]
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), width_ratios=(1.35, 1), layout='constrained')
    h_sgn, = a.plot(p0[:, 1], p0[:, 2], color=hs.NAVY, ls='-', lw=1.4, label='Serre–Green–Naghdi ($n=513$)')
    h_rsv, = a.plot(p0[:, 1], p0[:, 3], color=hs.WINE, ls='--', lw=1.35, label='Regularised Saint-Venant ($n=513$)')
    h_wide, = a.plot(p0[:, 1], p0[:, 4], color=hs.OCHRE, ls='-.', lw=1.3, label='Regularised Saint-Venant ($n=257$)')
    a.axhline(0.55, color=hs.SLATE, ls=':', lw=0.9)
    a.text(323, 0.565, 'bank', color=hs.SLATE, fontsize=8.5, ha='right', va='bottom')
    a.set(title='Surface at $t = 20$ s', xlabel='Position  $x$ (m)', ylabel='Elevation  $η$ (m)', xlim=(245, 325), ylim=(-0.03, 0.72))
    b.plot(p1[:, 1], p1[:, 2], color=hs.NAVY, ls='-', lw=1.35, marker='o', ms=4.5, mew=1.2, fillstyle='none')
    b.plot(p1[:, 1], p1[:, 3], color=hs.WINE, ls='--', lw=1.35, marker='s', ms=4.5, mew=1.2, fillstyle='none')
    b.set(title='Steepest front slope', xlabel='Spacing of the points over  $d$', ylabel='Maximum  $-∂η/∂x$', xlim=(0.12, 1.12), ylim=(0.0, 0.40))
    fig.legend([h_sgn, h_rsv, h_wide], ['Serre–Green–Naghdi', 'Regularised Saint-Venant ($n=513$)', 'Regularised Saint-Venant ($n=257$)'], loc='outside upper center', ncol=3)
    hs.check_overlaps(fig)
    save(fig, 'tut_front', 'A raised front in Serre-Green-Naghdi breaks into crests that top the bank while Regularised Saint-Venant stays flat and steepens without limit as the spacing shrinks.')


def tut_discretizations():
    z = data('tut_discretizations')
    th = z[:, 0]
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.0), width_ratios=(1.1, 1.0), layout='constrained')
    # Left panel: Bloch phase speed ratio c_h / c vs theta
    a.plot(th, z[:, 1], color=hs.SLATE, ls=':', lw=1.0, label='Fourier')
    a.plot(th, z[:, 5], color=hs.NAVY, ls='-', lw=1.35, label='CG ($p=3$)')
    a.plot(th, z[:, 6], color=hs.TEAL, ls='--', lw=1.35, label='DG ($p=3$)')
    a.plot(th, z[:, 2], color=hs.PLUM, ls='-.', lw=1.3, label='Compact 6')
    a.plot(th, z[:, 3], color=hs.WINE, ls=(0, (5, 2)), lw=1.3, label='SBP 4')
    a.plot(th, z[:, 4], color=hs.OCHRE, ls='-', lw=1.1, marker='s', ms=3.4, mfc='white', mew=0.9, markevery=16, label='FV CWENO')
    a.axvline(np.pi / 2, color=hs.MIST, ls='--', lw=0.8, zorder=0)
    a.text(np.pi / 2 + 0.06, 0.22, '4 cells', color=hs.SLATE, fontsize=7.5, va='bottom')
    a.set(title='(a) Serre–Green–Naghdi Bloch phase speed', xlabel=r'Cell phase  $\theta = k\Delta x$ (rad)',
          ylabel=r'Phase speed ratio  $c_h / c$', xlim=(0, np.pi), ylim=(-0.03, 1.12),
          xticks=[0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi],
          xticklabels=['0', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$'])
    # Inset on left panel zooming near 1
    ins_a = a.inset_axes([0.11, 0.19, 0.36, 0.38])
    ins_a.set_facecolor(hs.PAPER)
    ins_a.plot(th, z[:, 1], color=hs.SLATE, ls=':', lw=0.9)
    ins_a.plot(th, z[:, 5], color=hs.NAVY, ls='-', lw=1.1)
    ins_a.plot(th, z[:, 6], color=hs.TEAL, ls='--', lw=1.1)
    ins_a.plot(th, z[:, 2], color=hs.PLUM, ls='-.', lw=1.0)
    ins_a.set(xlim=(0, np.pi), ylim=(0.988, 1.012), xticks=[0, np.pi / 2, np.pi],
              xticklabels=['0', r'$\pi/2$', r'$\pi$'], yticks=[0.99, 1.0, 1.01])
    ins_a.tick_params(labelsize=6.5, length=2.2, pad=1.5)
    # Right panel: Ritter dry-bed dam break at t = 0.5
    x = z[:, 7]
    b.plot(x, z[:, 8], color=hs.MIST, lw=3.8, solid_capstyle='round', label='Ritter exact')
    b.plot(x, z[:, 9], color=hs.WINE, ls='--', lw=1.25, label='MUSCL + HLL')
    b.plot(x, z[:, 10], color=hs.NAVY, ls='-', lw=1.25, label='CWENO + HLLC')
    b.set(title='(b) Dry-bed dam release at $t = 0.5$', xlabel='Position  $x$', ylabel='Water depth  $H$',
          xlim=(-0.6, 1.2), ylim=(-0.03, 1.08), xticks=[-0.5, 0.0, 0.5, 1.0])
    # Inset on right panel zooming near dry tip
    ins_b = b.inset_axes([0.52, 0.45, 0.44, 0.45])
    ins_b.set_facecolor(hs.PAPER)
    ins_b.plot(x, z[:, 8], color=hs.MIST, lw=3.2, solid_capstyle='round')
    ins_b.plot(x, z[:, 9], color=hs.WINE, ls='--', lw=1.1)
    ins_b.plot(x, z[:, 10], color=hs.NAVY, ls='-', lw=1.1)
    ins_b.set(xlim=(0.55, 1.05), ylim=(-0.002, 0.085), xticks=[0.6, 0.8, 1.0], yticks=[0, 0.04, 0.08])
    ins_b.tick_params(labelsize=6.5, length=2.2, pad=1.5)
    b.legend(loc='lower left', fontsize=7.5, frameon=False, handlelength=1.8)
    handles_a, labels_a = a.get_legend_handles_labels()
    fig.legend(handles_a, labels_a, loc='outside upper center', ncol=6, fontsize=7.5, columnspacing=1.0, handlelength=1.8)
    hs.check_overlaps(fig)
    save(fig, 'tut_discretizations', 'Bloch phase speed ratios across six spatial discretisations on Serre-Green-Naghdi (left) and Ritter dry-bed dam break depth at time 0.5 with MUSCL and CWENO finite volumes (right).')


DRAWINGS = dict(wall=wall, runup=runup, column=column, speed=speed, family=family, grid=grid, profiles=profiles, overtaking=overtaking,
                bore=bore, limits=limits, humps=humps, steady=steady, climb=climb, failures=failures, ladder=ladder, front=front,
                tut_wall=tut_wall, tut_digits=tut_digits, tut_equation=tut_equation, tut_front=tut_front,
                tut_discretizations=tut_discretizations, tables=tables)
if __name__ == '__main__':
    path = docs/'numbers.json'
    if sys.argv[1:] and path.exists():
        numbers.update(json.loads(path.read_text()))
    for name in sys.argv[1:] or DRAWINGS:
        DRAWINGS[name]()
    path.write_text(json.dumps(numbers, indent=2, ensure_ascii=False)+'\n')
