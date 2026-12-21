"""Apply the ENCODE3 re-extension (PI ruling D260) inside the table chain.

D260 recounted 870 uniform histone rows at their ENCODE3 published fragment length into their
own store (`measurements_ext_e3`), with their own extension table (`ext_encode3.tsv`). The chain
regenerates its extension table and its counts store from scratch, so without this step it
would put those rows back to the ENCODE4 length.

merge: the chain's extension table, with every recounted row replaced by its ENCODE3 row.
link:  point each recounted row of the chain's store at its ENCODE3 directory, but only when that
       directory's overlap gate passed against the counts.h5 the measurement holds NOW (sha256
       equal) and its extsize equals the merged table's. Any other recounted row is put on the
       recount list, so the chain recounts it with the merged table. This is what catches a
       measurement whose read set changed after D260 ran (C25M22, reversed by D263).

    python3 e3_apply.py merge <ext.tsv> <ext_encode3.tsv> <recount.txt> <out ext.tsv>
    python3 e3_apply.py link <merged ext.tsv> <recount.txt> <e3 store> <measurements> \
        <chain store> <need_ext.txt>
"""
import csv
import hashlib
import json
import os
import sys


def ids(path):
    return [ln.strip() for ln in open(path) if ln.strip() and not ln.startswith("#")]


def read_tsv(path):
    with open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return rd.fieldnames, list(rd)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def merge(ext, e3, recount, out):
    cols, rows = read_tsv(ext)
    e3cols, e3rows = read_tsv(e3)
    if cols != e3cols:
        sys.exit("the chain's extension table and ext_encode3.tsv do not share a column order")
    want = set(ids(recount))
    e3by = {r["measurement_id"]: r for r in e3rows if r["measurement_id"] in want}
    missing = want - set(e3by)
    if missing:
        sys.exit(f"{len(missing)} recounted ids have no row in {e3}, e.g. {sorted(missing)[:3]}")
    n = 0
    with open(out + ".tmp", "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            if r["measurement_id"] in e3by:
                r, n = e3by[r["measurement_id"]], n + 1
            w.writerow(r)
    os.replace(out + ".tmp", out)
    print(f"ext table {out}: {n} rows take the ENCODE3 length; "
          f"{len(want) - n} recounted ids are not in this table")


def link(ext, recount, store, meas, chain, need):
    extsize = {r["measurement_id"]: r["extsize"] for r in read_tsv(ext)[1]}
    need_ids = set(ids(need))
    linked, recount_here, absent = [], [], 0
    for mid in ids(recount):
        if mid not in extsize:
            absent += 1
            continue
        dest = os.path.join(chain, mid)
        src = os.path.join(store, mid)
        ok, why = False, ""
        try:
            prov = json.load(open(os.path.join(src, "provenance.json")))
            ref = prov["outputs"]["counts.h5"]["overlap_gate"]["reference_sha256"]
            cur = sha256(os.path.join(meas, mid, "counts.h5"))
            ok = (prov.get("gate_passed") is True and ref == cur
                  and str(prov["ext"]["extsize"]) == extsize[mid])
            why = "" if ok else (f"gate {prov.get('gate_passed')}, reference "
                                 f"{'equal' if ref == cur else 'differs'}, extsize "
                                 f"{prov['ext']['extsize']} vs {extsize[mid]}")
        except (OSError, KeyError, ValueError) as e:
            why = f"no usable ENCODE3 directory ({type(e).__name__})"
        if ok:
            if os.path.islink(dest):
                os.unlink(dest)
            if os.path.isdir(dest):
                sys.exit(f"{dest} is a real directory; refusing to replace it")
            os.symlink(src, dest)
            need_ids.discard(mid)
            linked.append(mid)
        else:
            if os.path.islink(dest):
                os.unlink(dest)
            need_ids.add(mid)
            recount_here.append((mid, why))
    with open(need + ".tmp", "w") as fh:
        fh.writelines(m + "\n" for m in sorted(need_ids))
    os.replace(need + ".tmp", need)
    print(f"ENCODE3 store: {len(linked)} rows linked to {store}; {len(recount_here)} recounted "
          f"here; {absent} recounted ids are not in these tables")
    for mid, why in recount_here:
        print(f"  RECOUNT {mid}: {why}")


if __name__ == "__main__":
    {"merge": merge, "link": link}[sys.argv[1]](*sys.argv[2:])
