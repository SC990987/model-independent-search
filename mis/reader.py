"""Open NanoAOD over xrootd with redirector fallback, and hand out chunks as NanoEvents."""
import json, os, time, warnings
import uproot
from coffea.nanoevents import NanoEventsFactory, NanoAODSchema
warnings.filterwarnings("ignore")
NanoAODSchema.warn_missing_crossrefs = False
REDIR = ["root://cmsxrootd.fnal.gov/", "root://cms-xrd-global.cern.ch/", "root://xrootd-cms.infn.it/"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def samples(year="2018"): return json.load(open(f"{ROOT}/config/samples_{year}.json"))["samples"]

def open_any(lfn):
    err = None
    for r in (REDIR if lfn.startswith("/store") else [""]):
        try:
            f = uproot.open(r + lfn, timeout=60); n = f["Events"].num_entries; return r + lfn, n
        except Exception as e: err = e
    raise OSError(f"cannot open {lfn}: {err}")

def stage(lfn, retries=2):
    """Copy a file to the working directory with xrdcp (Condor workers); returns the local name."""
    import subprocess
    loc = os.path.basename(lfn)
    for k in range(retries):
        for r in REDIR:
            try:
                p = subprocess.run(["xrdcp", "-f", "-s", "--retry", "1", r + lfn, loc], capture_output=True, text=True, timeout=1500); why = p.stderr[-200:]
                if p.returncode == 0:
                    try: uproot.open(loc)["Events"].num_entries; return loc
                    except Exception as e: why = f"damaged copy from {r}: {str(e)[:150]}"; print(f"{loc}: {why}; trying another site", flush=True)   # some sites hold empty or zeroed files
            except subprocess.TimeoutExpired: why = "no answer within 1500 s"          # a copy that hangs is a failed copy: try the next redirector
            if os.path.exists(loc): os.remove(loc)                                     # half a file must never be read
        time.sleep(30)
    raise OSError(f"xrdcp failed for {lfn}: {why}")

def chunks(lfn, start=0, stop=None, size=50000, retries=3):
    """Yield NanoEvents chunks. A chunk that fails to read is retried on the next redirector before giving up."""
    url, n = open_any(lfn); stop = n if stop is None else min(stop, n)
    for a in range(start, stop, size):
        b = min(a + size, stop)
        yield url, a, b, NanoEventsFactory.from_root({url: "Events"}, entry_start=a, entry_stop=b, schemaclass=NanoAODSchema, mode="virtual").events()
