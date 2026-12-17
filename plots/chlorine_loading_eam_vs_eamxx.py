import sys
from scipy.io import netcdf_file
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = netcdf_file(sys.argv[1], mmap=False)
dates = [int(x) for x in d.variables['date'][:]]
vals  = [float(x) for x in d.variables['chlorine_loading'][:]]
out = sys.argv[2]
YMD = 20100101
ML = [31,28,31,30,31,30,31,31,30,31,30,31]

def ymd(date): return date//10000, (date//100)%100, date%100
def approx_days(y,m,dd): return y*365 + m*30 + dd          # EAMxx compute_number_days_from_zero
def noleap_days(y,m,dd): return y*365 + sum(ML[:m-1]) + dd - 1
def tdiv(a,b):  # C++ int division (truncate toward zero)
    q = abs(a)//abs(b); return q if (a>=0) == (b>0) else -q

# model dates: daily, noleap, starting at 2010-01-01 (offset makes start date irrelevant)
NY = 8
model = []
y,m,dd = 2010,1,1
for _ in range(365*NY+1):
    model.append((y,m,dd))
    dd += 1
    if dd > ML[m-1]: dd, m = 1, m+1
    if m > 12: m, y = 1, y+1
t0 = approx_days(*model[0])
off = approx_days(*ymd(YMD)) - t0

# master
mv = [v for dt,v in zip(dates,vals) if dt >= YMD]
mt = [approx_days(*ymd(dt)) - off for dt in dates if dt >= YMD]
def master(c):
    idx = 0
    for i in range(len(mv)):
        if c > mt[i]: idx = i; break
    delt = tdiv(c - mt[idx], mt[idx+1] - mt[idx])
    return mv[idx] + delt*(mv[idx+1]-mv[idx])
# PR 9290
pt = [approx_days(*ymd(dt)) - off for dt in dates]
def pr(c):
    n = len(vals)
    if n == 1 or c <= pt[0]: return vals[0]
    if c >= pt[-1]: return vals[-1]
    idx = 0
    for i in range(n-1):
        if pt[i] <= c: idx = i
        else: break
    return vals[idx] + (c-pt[idx])/(pt[idx+1]-pt[idx])*(vals[idx+1]-vals[idx])
# EAM FIXED
i0 = max(i for i,dt in enumerate(dates) if dt <= YMD)
a, b = noleap_days(*ymd(dates[i0])), noleap_days(*ymd(dates[i0+1]))
w = (noleap_days(*ymd(YMD)) - a)/(b-a)
eam = vals[i0] + w*(vals[i0+1]-vals[i0])

x = [i/365 for i in range(len(model))]
ym = [master(approx_days(*md)) for md in model]
yp = [pr(approx_days(*md)) for md in model]
print("EAM", eam, "master start", ym[0], "PR start", yp[0], "master end", ym[-1], "PR end", yp[-1])

# file records placed on the same axis (EAMxx shift: 2010-01-01 -> year 0)
rx = [(noleap_days(*ymd(dt)) - noleap_days(*ymd(YMD)))/365 for dt in dates]
rec = [(a_,v) for a_,v in zip(rx,vals) if -0.6 <= a_ <= NY]

TXT, TXT2, GRID = "#1f1f1f", "#6b6b6b", "#e7e7e7"
C_EAM, C_MAS, C_PR = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": GRID, "axes.labelcolor": TXT2,
                     "xtick.color": TXT2, "ytick.color": TXT2})
fig, ax = plt.subplots(figsize=(10, 5.6))
ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
for s in ("top","right"): ax.spines[s].set_visible(False)
ax.plot([r[0] for r in rec], [r[1] for r in rec], ls="none", marker="o", ms=7,
        color="#9c9c9c", mec="white", mew=1.5, zorder=3, label="Data file records (1 July each year)")
ax.plot(x, yp, color=C_PR, lw=2, label="EAMxx PR 9290", zorder=4)
ax.plot(x, ym, color=C_MAS, lw=2, drawstyle="steps-post", label="EAMxx master", zorder=5)
ax.plot([x[0], x[-1]], [eam, eam], color=C_EAM, lw=2, label="EAM (FIXED at 2010-01-01)", zorder=6)
# direct labels at right end
ax.annotate(f"EAM  {eam:.4f}", (x[-1], eam), xytext=(6,0), textcoords="offset points", va="center", color=TXT)
ax.annotate("EAMxx master", (x[-1], ym[-1]), xytext=(6,0), textcoords="offset points", va="center", color=TXT)
ax.annotate("EAMxx PR 9290", (x[-1], yp[-1]), xytext=(6,0), textcoords="offset points", va="center", color=TXT)
ax.annotate(f"master starts at {ym[0]:.4f}\n(2010-07-01 record)", (0.15, ym[0]), xytext=(0.1, 3.236),
            textcoords="data", color=TXT2, fontsize=10,
            arrowprops=dict(arrowstyle="-", color=TXT2, lw=0.8))
ax.set_xlim(-0.6, NY); ax.set_xlabel("Model years since start (start mapped to chlorine_loading_ymd = 2010-01-01)")
ax.set_ylabel("Chlorine loading (EESC, ppbv)")
ax.set_title("LINOZ chlorine loading: EAM vs EAMxx (F2010 settings)", loc="left", color=TXT, fontsize=13, pad=26)
ax.text(0, 1.02, "Computed offline by re-implementing each code path on Linoz_Chlorine_Loading_CMIP6_0003-2017_c20171114.nc; restarts not included",
        transform=ax.transAxes, color=TXT2, fontsize=9)
ax.legend(frameon=False, loc="lower left", fontsize=10)
fig.subplots_adjust(right=0.84)
fig.savefig(out, dpi=200)
