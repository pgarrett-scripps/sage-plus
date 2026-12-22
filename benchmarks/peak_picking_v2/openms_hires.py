#!/usr/bin/env python3
"""Reference arm: pick an mzML of profile spectra with OpenMS PeakPickerHiRes at its defaults.

usage: openms_hires.py PROFILE.mzML OUT.mzML   (all MS levels; run with pyopenms installed)
"""
import sys

import pyopenms as oms


def main() -> None:
    source, target = sys.argv[1:3]
    exp = oms.MSExperiment()
    oms.MzMLFile().load(source, exp)
    picker = oms.PeakPickerHiRes()
    params = picker.getParameters()
    params.setValue("ms_levels", [1, 2])
    picker.setParameters(params)
    picked = oms.MSExperiment()
    picker.pickExperiment(exp, picked, True)
    oms.MzMLFile().store(target, picked)


if __name__ == "__main__":
    main()
