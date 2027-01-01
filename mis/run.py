"""Job driver: python -m mis.run --sample NAME --files 0:2 --max-events N --out out.npz [--year 2018] [--skip-events K]
--skip-events K --max-events N processes events K .. K+N-1, counted from the start of the first file given: one large file can be split over
several jobs. --max-bins B writes several outputs (out.npz, out.p1.npz, ...) so that none holds more than B filled histogram bins:
memory grows with the number of bins (about 1.5 GB + 0.3 GB per million), and in samples with many objects (four tops, ttZ, ttH)
one input file alone would exceed 6 GB. Each output carries its own sums of weights; the merge adds them up per dataset."""
import argparse, os, time, json, sys, resource
from . import reader
from .processor import Classifier
# Errors that mean "this file could not be read" (network, missing replica, damaged copy). A file that fails is reported, the job ends with
# exit code 3 and its line must be resubmitted; anything else is a bug and stops the job.
import uproot
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
READERR = (OSError, TimeoutError, uproot.DeserializationError)

def main():
    p = argparse.ArgumentParser(); p.add_argument("--sample", required=True); p.add_argument("--files", default="0:1"); p.add_argument("--max-events", type=int, default=0)
    p.add_argument("--out", required=True); p.add_argument("--year", default="2018"); p.add_argument("--data", action="store_true", help="the sample is a collision data set (config/data_<year>.json); only the sideband prediction is written"); p.add_argument("--chunk", type=int, default=50000); p.add_argument("--select", default="", help="tautau / notautau: keep only that part of a Drell-Yan sample"); p.add_argument("--skip-events", type=int, default=0); p.add_argument("--max-bins", type=int, default=0, help="start a new output file (out.p1.npz, ...) before the number of filled histogram bins exceeds this"); p.add_argument("--stage", action="store_true", help="xrdcp each file locally first"); a = p.parse_args()
    S = (json.load(open(f"{ROOT}/config/data_{a.year}.json"))["samples"] if a.data else reader.samples(a.year))[a.sample]; i, j = map(int, a.files.split(":")); files = S["files"][i:j]; t0 = time.time(); left = a.max_events or 10**12; skip = a.skip_events; done, failed = [], []
    new = lambda: Classifier(S["process"], a.year, a.select, a.sample, S["group"], S.get("pd") if a.data else None); st = dict(proc=new(), part=0, events=0, bpe=0.0)
    def save():
        """Write the present accumulator as one output (out.npz, out.p1.npz, ...). Every output is complete in itself: its own sums of weights."""
        proc = st["proc"]; dt = time.time() - t0; m = proc.meta; path = a.out if st["part"] == 0 else a.out[:-4] + f".p{st['part']}.npz"
        extra = dict(select=a.select, sample=a.sample, skip_events=a.skip_events, max_events=a.max_events, part=st["part"], group=S["group"], data=S.get("pd") if a.data else None, files_done=list(done), files_failed=list(failed), seconds=dt, maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
        proc.save(path, extra); st["events"] += m["events"]
        print(f"{a.sample}{' part ' + str(st['part']) if st['part'] else ''}: {m['events']} events ({m['overlap_removed']} removed as double counting), {int(proc.T[3][0])} histogram bins, {dt:.0f}s = {st['events']/max(dt, 1e-9):.0f} ev/s, {extra['maxrss_mb']:.0f} MB, failed files {len(failed)}", flush=True); st["part"] += 1
    for f in files:
        loc = None
        try:
            src = loc = reader.stage(f) if a.stage else None; src = src or f
            got = 0; nf = reader.open_any(src)[1]; x = 0
            if skip:                                  # events to skip are counted over the files in order
                if skip >= nf: skip -= nf; continue
                x, skip = skip, 0
            stop = min(nf, x + left)
            while x < stop:
                proc = st["proc"]; size = a.chunk
                if a.max_bins:                        # memory grows with the number of filled bins: keep every output below max_bins
                    nb = int(proc.T[3][0]); bpe = max(st["bpe"], nb / max(proc.meta["events"], 1))
                    if proc.meta["events"] and nb + 2000 * bpe > a.max_bins: save(); st["proc"] = proc = new(); nb = 0
                    size = 10000 if bpe == 0 else int(min(a.chunk, max(2000, 0.5 * (a.max_bins - nb) / bpe)))
                y = min(x + size, stop); ev = next(reader.chunks(src, x, y, y - x))[3]
                for k in range(3):
                    try: proc.process(ev); break
                    except READERR as e:
                        if k == 2: raise
                        time.sleep(20 * (k + 1)); ev = next(reader.chunks(src, x, y, y - x))[3]
                got += y - x; x = y; st["bpe"] = max(st["bpe"] * 0.5, int(proc.T[3][0]) / max(proc.meta["events"], 1))
            left -= got; done.append(f)
        except READERR as e: left -= got; failed.append([f, str(e)[:200]]); print("FAILED FILE", f, str(e)[:200], flush=True)
        finally:
            if loc and os.path.exists(loc): os.remove(loc)
        if left <= 0: break
    save()
    sys.exit(2 if failed and not done else 3 if failed else 0)
if __name__ == "__main__": main()
