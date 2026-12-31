"""Job driver: python -m mis.run --sample NAME --files 0:2 --max-events N --out out.npz [--year 2018]"""
import argparse, os, time, json, sys, resource
from . import reader
from .processor import Classifier
def main():
    p = argparse.ArgumentParser(); p.add_argument("--sample", required=True); p.add_argument("--files", default="0:1"); p.add_argument("--max-events", type=int, default=0)
    p.add_argument("--out", required=True); p.add_argument("--year", default="2018"); p.add_argument("--chunk", type=int, default=50000); p.add_argument("--select", default="", help="tautau / notautau: keep only that part of a Drell-Yan sample"); p.add_argument("--stage", action="store_true", help="xrdcp each file locally first"); a = p.parse_args()
    S = reader.samples(a.year)[a.sample]; i, j = map(int, a.files.split(":")); files = S["files"][i:j]; proc = Classifier(S["process"], a.year, a.select); t0 = time.time(); left = a.max_events or 10**12; done, failed = [], []
    for f in files:
        loc = None
        try:
            src = loc = reader.stage(f) if a.stage else None; src = src or f
            n0 = proc.meta["events"]
            for url, x, y, ev in reader.chunks(src, 0, left if left < 10**12 else None, a.chunk):
                for k in range(3):
                    try: proc.process(ev); break
                    except (OSError, TimeoutError) as e:
                        if k == 2: raise
                        time.sleep(20 * (k + 1)); ev = next(reader.chunks(src, x, y, y - x))[3]
            left -= proc.meta["events"] - n0; done.append(f)
        except (OSError, TimeoutError) as e: failed.append([f, str(e)[:200]]); print("FAILED FILE", f, str(e)[:200], flush=True)
        finally:
            if loc and os.path.exists(loc): os.remove(loc)
        if left <= 0: break
    dt = time.time() - t0; extra = dict(select=a.select, sample=a.sample, group=S["group"], files_done=done, files_failed=failed, seconds=dt, maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    proc.save(a.out, extra); m = proc.meta
    print(f"{a.sample}: {m['events']} events ({m['overlap_removed']} removed as double counting), {int(proc.T[3][0])} histogram bins, {dt:.0f}s = {m['events']/dt:.0f} ev/s, {extra['maxrss_mb']:.0f} MB, failed files {len(failed)}")
    sys.exit(2 if failed and not done else 0)
if __name__ == "__main__": main()
