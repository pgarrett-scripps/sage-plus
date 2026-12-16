"""Plant a problem in an mzML (plain or .gz) and write a plain-mzML.gz copy without the index.

usage: plant.py IN OUT [--truncate-after MIN] [--scale F] [--dead START END] [--precursor-ppm PPM]

--truncate-after MIN  drop every spectrum after MIN minutes (a failed or stopped acquisition)
--scale F             multiply every intensity by F (a blank-like injection)
--dead START END      in [START, END) minutes drop MS2 spectra and scale MS1 intensities x0.01
                      (a spray or LC failure)
--precursor-ppm PPM   shift precursor m/z (selected ion and isolation window target) by PPM
                      (a miscalibrated precursor)
Prints the number of spectra kept, dropped and changed.
"""
import argparse, base64, gzip, re, sys, zlib
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("inp"); p.add_argument("out")
p.add_argument("--truncate-after", type=float)
p.add_argument("--scale", type=float)
p.add_argument("--dead", type=float, nargs=2)
p.add_argument("--precursor-ppm", type=float)
a = p.parse_args()

opener = gzip.open if a.inp.endswith(".gz") else open
RT = re.compile(r'name="scan start time" value="([0-9.eE+-]+)"[^>]*unitName="(minute|second)"|'
                r'value="([0-9.eE+-]+)" name="scan start time"[^>]*unitName="(minute|second)"')
LEVEL = re.compile(r'value="(\d)" name="ms level"|name="ms level" value="(\d)"')
PREC = re.compile(r'(name="(?:selected ion m/z|isolation window target m/z)" value=")([0-9.eE+-]+)(")|'
                  r'(value=")([0-9.eE+-]+)(" name="(?:selected ion m/z|isolation window target m/z)")')
ARRAY = re.compile(r"<binaryDataArray .*?</binaryDataArray>", re.S)


def rt_minutes(block):
    m = RT.search(block)
    if not m:
        return None
    value, unit = (m.group(1), m.group(2)) if m.group(1) else (m.group(3), m.group(4))
    return float(value) / (60.0 if unit == "second" else 1.0)


def level(block):
    m = LEVEL.search(block)
    return int(m.group(1) or m.group(2)) if m else None


SUMMARY = re.compile(r'(name="(?:total ion current|base peak intensity)" value=")([0-9.eE+-]+)(")|'
                     r'(value=")([0-9.eE+-]+)(" name="(?:total ion current|base peak intensity)")')


def scale_intensity(block, factor):
    """Scale the intensity array and the spectrum's recorded TIC and base peak intensity."""
    def fix_summary(m):
        if m.group(1):
            return f"{m.group(1)}{float(m.group(2)) * factor:.6g}{m.group(3)}"
        return f"{m.group(4)}{float(m.group(5)) * factor:.6g}{m.group(6)}"
    block = SUMMARY.sub(fix_summary, block)

    def fix(m):
        arr = m.group(0)
        if "intensity array" not in arr:
            return arr
        dtype = np.float64 if "64-bit float" in arr else np.float32
        compressed = "zlib compression" in arr
        b = re.search(r"<binary>(.*?)</binary>", arr, re.S)
        raw = base64.b64decode(b.group(1)) if b.group(1) else b""
        if compressed and raw:
            raw = zlib.decompress(raw)
        values = (np.frombuffer(raw, dtype=dtype) * factor).astype(dtype).tobytes()
        if compressed:
            values = zlib.compress(values)
        enc = base64.b64encode(values).decode()
        arr = arr[: b.start(1)] + enc + arr[b.end(1):]
        return re.sub(r'encodedLength="\d+"', f'encodedLength="{len(enc)}"', arr, count=1)
    return ARRAY.sub(fix, block)


def shift_precursor(block, ppm):
    def fix(m):
        if m.group(1):
            return f"{m.group(1)}{float(m.group(2)) * (1 + ppm * 1e-6):.8f}{m.group(3)}"
        return f"{m.group(4)}{float(m.group(5)) * (1 + ppm * 1e-6):.8f}{m.group(6)}"
    return PREC.sub(fix, block)


kept = dropped = changed = 0
with opener(a.inp, "rt", encoding="utf-8") as src, gzip.open(a.out, "wt", encoding="utf-8", compresslevel=1) as dst:
    block = None
    for line in src:
        if block is not None:
            block.append(line)
            if "</spectrum>" in line:
                text = "".join(block); block = None
                rt, lvl = rt_minutes(text), level(text)
                if a.truncate_after is not None and rt is not None and rt > a.truncate_after:
                    dropped += 1; continue
                new = text
                if a.dead and rt is not None and a.dead[0] <= rt < a.dead[1]:
                    if lvl and lvl >= 2:
                        dropped += 1; continue
                    new = scale_intensity(new, 0.01)
                if a.scale is not None:
                    new = scale_intensity(new, a.scale)
                if a.precursor_ppm is not None and lvl and lvl >= 2:
                    new = shift_precursor(new, a.precursor_ppm)
                changed += new != text; kept += 1
                dst.write(new)
            continue
        if "<spectrum " in line:
            block = [line]
            if "</spectrum>" in line:  # one-line spectrum: not expected
                sys.exit("one-line spectrum element not supported")
            continue
        s = line.strip()
        if s.startswith(("<indexedmzML", "</indexedmzML", "<indexListOffset", "<fileChecksum")):
            continue
        if s.startswith("<indexList"):
            break
        dst.write(line)
print(f"kept {kept} dropped {dropped} changed {changed}")
