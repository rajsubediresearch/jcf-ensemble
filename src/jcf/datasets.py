"""Design of every JCF dataset: data file, window design, models, bounds.

    D = dataset("covid")      dict with the fields below
    KEYS                      all dataset keys

Fields
    key, file, disease, datatype   input file (in data/) and labels
    method1, dist1                 QuantDiffForecast estimation method / error structure
    W, H                           calibration window length and forecast horizon (time steps)
    shift                          steps between consecutive forecast origins
    tstarts                        window-start rows (1-based) of every window, in order
    scoreH                         horizons reported (cumulative mean WIS over steps 1..h)
    models                         member model keys (see models.py)
    bounds[MODEL]                  dict(LB, UB, initial) for that model on this dataset
    numstartpoints, B              optimizer starts and bootstrap size
    datesfile                      CSV mapping row index t to calendar date ('' if none)

Window design. Window w uses rows tstarts[w-1] .. tstarts[w-1]+W-1 and forecasts the
next H rows; its forecast origin is the first forecasted row. JCF uses the previous
window's forecast skill only over the s = min(shift, H) steps already observed at the
current origin, so no future data leak into the weights.

Negative-binomial datasets (dist1 = 2: flu and the three outbreaks) use the
toolbox's NB bootstrap noise with VAR = factor * mean, where factor is the Pearson
dispersion of the window's data around the fitted curve. A window with factor <= 1
falls back to Poisson noise; the noise actually used is stored with each member.
"""
import quantdiffforecast as q

from .models import MODELS
from .paths import DATA

KEYS = ["ebola", "covid", "covid42", "flu", "ili_nat", "ili_r2", "ili_r6", "ili_r10",
        "ebola_sl", "mpox_us", "measles_jal"]


def _bnd(LB, UB, initial):
    return dict(LB=list(LB), UB=list(UB), initial=list(initial))


def _covid():
    # Daily US deaths, 7-day trailing mean, final data vintage (09-May-2022) of the
    # Chowell et al. 2022 PLOS Comput Biol repository; row t = 0 is 27-Feb-2020.
    # Origins every Monday 01-Jun-2020 .. 28-Feb-2022 (92 windows). LSQ, normal errors.
    K = (1, 1e9)
    return dict(
        key="covid", file="covid-deaths-usa-daily-ma7.txt", disease="COVID-19 USA", datatype="deaths",
        method1=0, dist1=0, W=90, H=30, shift=7, tstarts=list(range(6, 644, 7)),
        scoreH=[7, 10, 20, 30], models=["GGM", "GLM", "RICH", "GOMK"],
        datesfile="covid-deaths-usa-daily-ma7_dates.csv", numstartpoints=10, B=300,
        bounds={
            # r upper bounds for GGM/GLM are large: as p -> 0 the models approach constant
            # incidence r*C^p, so r must reach the scale of daily deaths.
            "GGM": _bnd([1e-4, 0], [1e5, 1], [0.2, 0.8]),
            "GLM": _bnd([1e-4, 0, K[0]], [1e5, 1, K[1]], [0.2, 0.8, 1e5]),
            "RICH": _bnd([1e-4, 1e-4, K[0]], [1e3, 10, K[1]], [0.05, 1, 1e5]),
            "GOMK": _bnd([1e-4, K[0]], [5, K[1]], [0.02, 1e5]),
        })


def _weekly4(K0, init):
    """Bounds shared by flu, ILI and the outbreaks (GGM, GLM, RICH, GOMK)."""
    K = (K0, 1e9)
    return {
        "GGM": _bnd([1e-4, 0], [1e6, 1], [0.5, 0.8]),
        "GLM": _bnd([1e-4, 0, K[0]], [1e6, 1, K[1]], [0.5, 0.8, init]),
        "RICH": _bnd([1e-4, 1e-4, K[0]], [1e3, 10, K[1]], [0.3, 1, init]),
        "GOMK": _bnd([1e-4, K[0]], [10, K[1]], [0.2, init]),
    }


def dataset(key):
    key = key.lower()
    if key == "covid":
        return _covid()
    if key == "covid42":
        # Same series, origins and horizon as covid, 42-day calibration windows.
        D = _covid()
        D.update(key="covid42", W=42, tstarts=list(range(6 + 90 - 42, 643 + 90 - 42 + 1, 7)))
        return D
    if key == "flu":
        # Weekly US influenza hospital admissions (NHSN), 05-Feb-2022 .. 31-Oct-2026, 248 weeks.
        D = dict(key="flu", file="flu-hosp-usa-weekly.txt", disease="Influenza USA",
                 datatype="hospitalizations", method1=0, dist1=2, W=12, H=4, shift=1,
                 tstarts=list(range(1, 248 - 12 - 4 + 2)), scoreH=[1, 2, 3, 4],
                 models=["GGM", "GLM", "RICH", "GOMK"], datesfile="flu-hosp-usa-weekly_dates.csv",
                 numstartpoints=10, B=300)
        D["bounds"] = _weekly4(1, 1e5)
        D["bounds"]["GGM"]["initial"] = [0.5, 0.8]
        return D
    if key == "ebola":
        # Simulated Ebola scenario 1 (45 weeks), PH 8280 design, 6 non-overlapping windows.
        return dict(key="ebola", file="ebola-scenario-1.txt", disease="Ebola Scenario 1",
                    datatype="cases", method1=0, dist1=0, W=20, H=4, shift=4,
                    tstarts=list(range(1, 45 - 20 - 4 + 2, 4)), scoreH=[1, 2, 3, 4],
                    models=["GLM", "RICH", "GOMK"], datesfile="", numstartpoints=20, B=300,
                    bounds={"GLM": _bnd([0.001, 0, 100], [1e3, 1, 1e9], [0.1, 0.5, 2000]),
                            "RICH": _bnd([0.001, 1e-4, 100], [1e3, 10, 1e9], [0.1, 1, 10000]),
                            "GOMK": _bnd([0.001, 100], [10, 1e9], [0.1, 5000])})
    if key in ("ili_nat", "ili_r2", "ili_r6", "ili_r10"):
        # Weighted ILI (%), ILINet via the FluSight Network, seasons 2010/11-2018/19,
        # weeks 41-24; nine seasons stacked, windows never cross a season boundary.
        loc = key.split("_", 1)[1]
        names = {"nat": "US National", "r2": "HHS Region 2", "r6": "HHS Region 6", "r10": "HHS Region 10"}
        W, H = 12, 4
        blocks = [(1, 36), (37, 72), (73, 108), (109, 144), (145, 181), (182, 217), (218, 253),
                  (254, 289), (290, 325)]
        tstarts = [t for a, b in blocks for t in range(a, b - W - H + 2)]
        return dict(key=key, file=f"ili-{loc}-weekly.txt", disease=f"ILI {names[loc]}", datatype="wILI (%)",
                    method1=0, dist1=0, W=W, H=H, shift=1, tstarts=tstarts, scoreH=[1, 2, 3, 4],
                    models=["GGM", "GLM", "RICH", "GOMK"], datesfile=f"ili-{loc}-weekly_dates.csv",
                    numstartpoints=10, B=300, bounds=_weekly4(0.1, 100))
    if key in ("ebola_sl", "mpox_us", "measles_jal"):
        # Single-wave outbreaks, weekly counts, 8-week windows, NB bootstrap noise.
        info = {"ebola_sl": ("ebola-sierraleone-2014-weekly.txt", "Ebola Sierra Leone 2014", 52),
                "mpox_us": ("mpox-usa-2022-weekly.txt", "Mpox USA 2022", 46),
                "measles_jal": ("measles-jalisco-2025-weekly.txt", "Measles Jalisco 2025", 43)}
        f, name, T = info[key]
        return dict(key=key, file=f, disease=name, datatype="cases", method1=0, dist1=2, W=8, H=4, shift=1,
                    tstarts=list(range(1, T - 8 - 4 + 2)), scoreH=[1, 2, 3, 4],
                    models=["GGM", "GLM", "RICH", "GOMK"], datesfile="", numstartpoints=10, B=300,
                    bounds=_weekly4(1, 1e4))
    raise KeyError(f"Unknown dataset {key!r}. Available: {', '.join(KEYS)}")


def options(D, model_key, B=None, numstartpoints=None, output_dir=None):
    """q.Options for one (dataset, model): the toolbox settings JCF uses for every member."""
    fc, labels = MODELS[model_key]
    b = D["bounds"][model_key]
    method1, dist1 = D["method1"], D["dist1"]
    if method1 in (1, 3, 4, 5):          # MLE methods set their own error structure
        dist1 = method1
    return q.Options(
        cadfilename1=D["file"], caddisease=D["disease"], datatype=D["datatype"],
        method1=method1, dist1=dist1,
        numstartpoints=D["numstartpoints"] if numstartpoints is None else numstartpoints,
        B=D["B"] if B is None else B,
        model=q.Model(fc=fc, name=model_key),
        params=q.Params(label=labels, LB=b["LB"], UB=b["UB"], initial=b["initial"],
                        fixed=[0] * len(labels), fixI0=1, logscale=True, polish=True,
                        polish_gradient_tol=1e-2, polish_budget=100),
        vars=q.Vars(label=["C"], initial=[1], fit_index=[0], fit_diff=[1]),   # fit incidence = increments of C
        windowsize1=D["W"], tstart1=D["tstarts"][0], tend1=D["tstarts"][0],
        printscreen1=False, getperformance=True, forecastingperiod=D["H"],
        input_dir=str(DATA), output_dir=output_dir)


def has_previous(D, w):
    """True if window w (1-based) has the window immediately before it in time."""
    return w >= 2 and D["tstarts"][w - 1] - D["tstarts"][w - 2] == D["shift"]


def origin_dates(D):
    """Calendar date of every row (index t = row - 1), or None."""
    if not D["datesfile"]:
        return None
    import pandas as pd
    d = pd.read_csv(DATA / D["datesfile"])
    return d.set_index("t")["date"].astype(str)
