"""Pure helpers for the whole-genome report assembler.

No sample data and no filesystem access. The checks in CI import this module
and exercise the functions below.
"""
import re

# Path lines from 05_y_haplogroup.py. The branch id is whatever YFull uses
# (O-F438, R-M207, N-M231, ...), not only haplogroup O.
Y_PATH_RE = re.compile(
    r"^\s+(\S+)\s+der=\s*(\d+)\s+anc=\s*(\d+)\s+n/a=\s*(\d+)\s+formed=(\S+)\s+tmrca=(\S+)\s*$"
)


def _num(token):
    if token in ("None", ".", "", "NA"):
        return None
    try:
        return int(token)
    except ValueError:
        return token


def parse_y_path(text):
    """Return the placed path, or [] when the caller wrote 'not assessed'."""
    if not text or text.lstrip().lower().startswith("not assessed"):
        return []
    rows = []
    for line in text.splitlines():
        m = Y_PATH_RE.match(line)
        if not m:
            continue
        rows.append({
            "snp": m.group(1),
            "der": int(m.group(2)),
            "anc": int(m.group(3)),
            "formed": _num(m.group(5)),
            "tmrca": _num(m.group(6)),
        })
    return rows


def copies_from_depth_ratio(ratio):
    """Integer copy number from depth / autosomal mean.

    Thresholds match the structural-variant step: below 0.2 is a homozygous
    deletion, below 0.75 a single copy, around 1 is two copies, around 1.5 is
    three. This is a depth estimate, not a clinical call.
    """
    if ratio is None:
        return None
    try:
        ratio = float(ratio)
    except (TypeError, ValueError):
        return None
    if ratio != ratio:  # NaN
        return None
    if ratio < 0.2:
        return 0
    if ratio < 0.75:
        return 1
    if ratio <= 1.25:
        return 2
    if ratio <= 1.8:
        return 3
    return int(round(ratio * 2))


def _n_alt(rows, rsid):
    for row in rows:
        if row.get("rsid") != rsid:
            continue
        raw = row.get("n_alt")
        if raw is None or raw == "":
            return None
        try:
            return int(raw)
        except (TypeError, ValueError):
            return None
    return None


def abo_summary(rows):
    """Common-allele ABO model from n_alt at three sites.

    rs8176719 alt is the O frameshift. rs8176746 and rs8176747 together are the
    B alleles. Anything ambiguous, missing, or discordant between the two B
    sites is 'not_assessed'. The string never names a subtype such as A102.
    """
    frameshift = _n_alt(rows, "rs8176719")
    b_a = _n_alt(rows, "rs8176746")
    b_b = _n_alt(rows, "rs8176747")
    if frameshift is None or b_a is None or b_b is None or b_a != b_b:
        return "not_assessed"
    b = b_a
    tail = "common-allele model; confirm by serology"
    if frameshift == 2 and b == 0:
        return f"predicted O ({tail})"
    if frameshift == 0 and b == 0:
        return f"predicted A ({tail})"
    if frameshift == 0 and b == 2:
        return f"predicted B ({tail})"
    if frameshift == 1 and b == 0:
        return f"predicted A/O ({tail})"
    if frameshift == 1 and b == 2:
        return f"predicted B/O ({tail})"
    if frameshift == 0 and b == 1:
        return f"predicted A/B ({tail})"
    return "not_assessed"


def rhd_summary(copies):
    """RHD from the measured copy number at the gene. Not a serology result."""
    if copies is None:
        return "not_assessed"
    if copies == 0:
        return "predicted D- (no depth across RHD; confirm by serology)"
    if copies == 1:
        return "predicted one RHD copy (confirm by serology)"
    if copies >= 2:
        return "predicted D+ (depth consistent with two or more copies; confirm by serology)"
    return "not_assessed"


def as_bool(value):
    return str(value).strip().lower() in ("1", "true", "t", "yes", "y")
