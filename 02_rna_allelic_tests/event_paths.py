"""Read eligibility, CIGAR decoding, event-path support and allele evidence for individual RNA templates."""

from __future__ import annotations

from collections import defaultdict
import hashlib, json

MATCH = {0, 7, 8}

PATHS = {"SE": ("INCLUSION", "SKIPPING"),
         "MXE": ("FIRST_EXON", "SECOND_EXON"),
         "A5SS": ("LONG", "SHORT"), "A3SS": ("LONG", "SHORT"),
         "RI": ("UNSPLICED_BOUNDARY", "SPLICED")}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def template_key(r):
    return r["tags"].get("RG", ""), r["name"]

def fragment_id(library, key):
    return hashlib.sha256(json.dumps([library, *key], separators=(",", ":")).encode()).hexdigest()

def record_key(r):
    return json.dumps(r, sort_keys=True, separators=(",", ":"))

def primary(r):
    return not r["flag"] & (256 | 2048)

def eligibility(r):
    f = r["flag"]
    for mask, reason in ((4, "UNMAPPED"), (256, "SECONDARY"), (2048, "SUPPLEMENTARY"),
                         (512, "QCFAIL")):
        if f & mask:
            return reason
    if f & 3 != 3 or f & 8:
        return "NOT_MAPPED_PROPER_PAIR"
    if bool(f & 64) == bool(f & 128):
        return "INVALID_MATE_FLAG"
    if r["tags"].get("NH") != 1:
        return "NH_NOT_1_OR_MISSING"
    if r["mapq"] != 255:
        return "MAPQ_NOT_255"
    if "vW" in r["tags"] and r["tags"]["vW"] != 1:
        return "WASP_EXPLICIT_NONPASS"
    return "PASS"

def firststrand(r, strand):
    same = ("-" if r["flag"] & 16 else "+") == strand
    return not same if r["flag"] & 64 else same

def decode(r):
    """M/=X bases only; I/D break contiguous overhang support; N is a junction."""
    p, q = r["start"], 0
    matches, runs, junctions = [], [], []
    cigar = r["cigar"]
    require(cigar and all(op in range(9) and n > 0 for op, n in cigar), "Invalid CIGAR")
    for i, (op, n) in enumerate(cigar):
        if op in MATCH:
            matches.append((p, p+n, q))
            if runs and runs[-1][1] == p and i and cigar[i-1][0] in MATCH:
                runs[-1] = (runs[-1][0], p+n)
            else:
                runs.append((p, p+n))
            p += n
            q += n
        elif op == 3:
            left = right = 0
            j = i-1
            while j >= 0 and cigar[j][0] in MATCH:
                left += cigar[j][1]
                j -= 1
            j = i+1
            while j < len(cigar) and cigar[j][0] in MATCH:
                right += cigar[j][1]
                j += 1
            junctions.append((p, p+n, left, right))
            p += n
        elif op == 2:
            p += n
        elif op in (1, 4):
            q += n
    require(r["seq"] is not None and q == len(r["seq"]), "CIGAR/SEQ length mismatch")
    require(r["qual"] is None or len(r["qual"]) == q, "QUAL length mismatch")
    return dict(matches=matches, runs=runs, junctions=junctions)

def base_at(r, decoded, p0, bq=10):
    for start, end, query in decoded["matches"]:
        if start <= p0 < end:
            q = query + p0-start
            if r["qual"] is None:
                return None, "NO_BASE_QUALITY", None
            quality = r["qual"][q]
            if quality < bq:
                return None, "LOW_BQ", quality
            return r["seq"][q].upper(), "OBSERVED", quality
    return None, "NO_ALIGNED_BASE", None

def common_views(event, p0):
    """SNP/side-specific equal-side contrasts. Never use alternative-only anchors."""
    return [r["role"] for r in event["regions"]
            if r["region_class"] == "COMMON" and r["start0"] <= p0 < r["end0"]]

def signals(event, view=None):
    result = []
    for j in event["junctions"]:
        a, b = j["left_exon_end0"], j["right_exon_start0"]
        if view and event["event_type"] in ("SE", "MXE"):
            region = next(r for r in event["regions"] if r["role"] == view)
            if view == "common_genomic_left" and a != region["end0"]:
                continue
            if view == "common_genomic_right" and b != region["start0"]:
                continue
        result.append((j["path"], "JUNCTION", a, b))
    if event["event_type"] == "RI":
        intron = next(r for r in event["regions"] if r["region_class"] == "RETAINED_INTRON")
        boundaries = [intron["start0"], intron["end0"]]
        if view == "common_genomic_left":
            boundaries = boundaries[:1]
        elif view == "common_genomic_right":
            boundaries = boundaries[1:]
        result += [("UNSPLICED_BOUNDARY", "CONTINUOUS", b, b) for b in boundaries]
    return result

def evidence(decoded, specs, overhang):
    paths, details = set(), []
    for path, kind, a, b in specs:
        if kind == "JUNCTION":
            for x, y, l, r in decoded["junctions"]:
                if (x, y) == (a, b) and min(l, r) >= overhang:
                    paths.add(path)
                    details.append([path, kind, a, b, l, r])
        else:
            for x, y in decoded["runs"]:
                if x <= a-overhang and y >= a+overhang:
                    paths.add(path)
                    details.append([path, kind, a, b, a-x, y-a])
    return paths, details

def pair_status(records):
    if len(records) != 2:
        return "MATE_MISSING" if len(records) == 1 else "PRIMARY_TEMPLATE_COLLISION"
    a, b = records
    if template_key(a) != template_key(b):
        return "TEMPLATE_KEY_MISMATCH"
    if bool(a["flag"] & 64) == bool(b["flag"] & 64):
        return "PRIMARY_TEMPLATE_COLLISION"
    for x, y in ((a, b), (b, a)):
        if x["next_contig"] != y["contig"] or x["next_start"] != y["start"]:
            return "MATE_COORDINATE_MISMATCH"
        if bool(x["flag"] & 32) != bool(y["flag"] & 16):
            return "MATE_ORIENTATION_MISMATCH"
    return "PASS"

def evaluate(records, event, anchor, view, overhang, bq=10, decoded=None):
    """One template, one SNP, one event-side contrast. Inspect both mates once."""
    result = dict(status="", allele="", path="", linkage="", duplicate=False,
                  optical_SQ=False, bases=[], path_evidence=[], read_lengths=[],
                  mate_status=pair_status(records))
    if result["mate_status"] != "PASS":
        result["status"] = result["mate_status"]
        return result
    result["duplicate"] = any(r["flag"] & 1024 for r in records)
    result["optical_SQ"] = any(r["tags"].get("DT") == "SQ" for r in records)
    for r in records:
        reason = eligibility(r)
        if reason != "PASS":
            result["status"] = reason
            return result
        if r["contig"] != event["contig"] or not firststrand(r, event["strand"]):
            result["status"] = "EVENT_STRAND_OR_CONTIG_MISMATCH"
            return result
    decoded = [decode(r) for r in records] if decoded is None else decoded
    p0 = anchor["pos1"]-1
    calls = [base_at(r, d, p0, bq) for r, d in zip(records, decoded)]
    observed = {v[0] for v in calls if v[0] is not None}
    result["bases"] = [[int(bool(r["flag"] & 128))+1, *call]
                       for r, call in zip(records, calls)]
    result["read_lengths"] = [len(r["seq"]) for r in records]
    all_paths = set()
    by_read = []
    for i, d in enumerate(decoded):
        global_paths, _ = evidence(d, signals(event), overhang)
        all_paths.update(global_paths)
        hit, details = evidence(d, signals(event, view), overhang)
        by_read.append(hit)
        result["path_evidence"] += [[i+1, *x] for x in details]
    paths = set().union(*by_read)
    if len(observed) > 1:
        result["status"] = "ALLELE_CONFLICT"
    elif observed and not observed <= {anchor["ref"], anchor["alt"]}:
        result["status"] = "NON_REF_ALT_BASE"
    elif len(all_paths) > 1:
        result["status"] = "PATH_CONFLICT"
    elif not observed:
        result["status"] = "NO_QUALIFIED_ANCHOR_BASE"
    elif not paths:
        result["status"] = "NO_SIDE_SPECIFIC_PATH"
    else:
        base = next(iter(observed))
        path = next(iter(paths))
        result.update(status="COUNTED", allele="REF" if base == anchor["ref"] else "ALT",
                      path=path,
                      linkage="DIRECT" if any(call[0] == base and path in hits
                                             for call, hits in zip(calls, by_read)) else "MATE_ONLY")
    return result
