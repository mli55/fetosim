# Maternal posture baseline

This research solver is isolated from the main simulator and the static Pages demo.
The C equations are the 2026-12-15 posture LPM. The bundled initialization and
parameter order preserve the research values of M_EMIN (0.06) and O_DPLAC (0.0904).
There is no additional MA_VSQ volume shift. The uterine and myometrial volumes
change through their own inflows and outflows.

The base preset uses the existing calibration of two caval resistances and the
lateral venous pressure drop to relative CO and IVC flow changes (Humphries 2019,
doi 10.1080/14767058.2018.1478958). The exploratory refit also uses aortic
bifurcation flow to set a common leg and uterine resistance multiplier.
Both presets leave the optional placental oxygen extensions off.

Run from the repository root with Python, NumPy and a C compiler.

    python tests/test_maternal_posture.py

From the directory containing the fetosim checkout, replay both postures with

    from fetosim.model.posture import baseline
    left, supine = baseline.traces()
    print(baseline.at_peak(left["hr_m"]), baseline.at_peak(supine["hr_m"]))

The input is a 20-minute train of four Gaussian pressure pulses (15 mmHg tone,
70 mmHg amplitude, 15 s standard deviation) following a separate 30-minute
settling period per posture. Cord compression and gain are both 1.
Only pulse times are required. No participant identifiers or measured traces
are included. Base is the default. Pass "refit" to traces for the stored alternative.

The regression test compares simulated outputs against a frozen numerical
reference. It checks reproducibility, volume conservation and the CO identity.
It does not test clinical validity.
