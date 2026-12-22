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
    # pick profile spectra only; spectra the file already stores as centroids pass unchanged
    picked = oms.MSExperiment()
    for spectrum in exp.getSpectra():
        if spectrum.getType() == oms.SpectrumSettings.SpectrumType.PROFILE:
            out = oms.MSSpectrum()
            picker.pick(spectrum, out)
            out.setType(oms.SpectrumSettings.SpectrumType.CENTROID)
            picked.addSpectrum(out)
        else:
            picked.addSpectrum(spectrum)
    oms.MzMLFile().store(target, picked)


if __name__ == "__main__":
    main()
