import pandas as pd
import re
import requests
import sys
import time

from ratelimit import limits, sleep_and_retry
from tenacity import retry, stop_after_attempt, wait_exponential
from tqdm import tqdm
from dateutil import parser


code_pattern = re.compile(
    r'\b(?:PVS1|PS\d+(?:_[a-z]+)?|PM\d+(?:_[a-z]+)?|PP\d+(?:_[a-z]+)?|BA1|BS\d+(?:_[a-z]+)?|BP\d+(?:_[a-z]+)?)\b',
    re.IGNORECASE
)

class_pattern = re.compile(
    r'\b(likely pathogenic|pathogenic|likely benign|benign|vus)\b',
    re.IGNORECASE
)

date_pattern = re.compile(
    r'TL\s*(\d{1,2}/\d{1,2}/\d{2,4})',
    re.IGNORECASE
)

# Matches VariantValidator's "not HGVS-compliant: Instead re-submit
# NC_000019.10:g.11089358C>A" style validation warnings and captures the
# genomic (NC_...) description to re-query with.
resubmit_pattern = re.compile(
    r'Instead re-submit\s+(NC_[\d]+\.[\d]+:g\.\S+)',
    re.IGNORECASE
)

def clean_date(d):
    if not isinstance(d, str):
        return None

    # remove trailing punctuation / text noise
    d = re.sub(r'[^0-9/]', '', d)

    return d if d else None

def parse_dates(dates):
    cleaned = [clean_date(d) for d in dates]
    cleaned = [d for d in cleaned if d]

    parsed = []
    for d in cleaned:
        try:
            parsed.append(parser.parse(d, dayfirst=True))
        except:
            continue

    return parsed

def normalise_code(c):

    c = re.sub(r"_supp(orting)?", "_Supporting", c, flags=re.I)
    c = re.sub(r"_mod(erate)?", "_Moderate", c, flags=re.I)
    c = re.sub(r"_str(ong)?", "_Strong", c, flags=re.I)

    return c

def extract_clean_codes(text):

    if pd.isna(text):
        return None

    text = str(text)

    # Try structured codes = class
    structured = re.search(
        r'([A-Z0-9_+\-]+)\s*=\s*'
        r'(likely pathogenic|pathogenic|likely benign|benign|vus)',
        text,
        re.IGNORECASE
    )

    codes = []

    if structured:
        codes = structured.group(1).split("+")
    else:
        # Fallback - grab all codes
        codes = code_pattern.findall(text)

    # Normalise + deduplicate
    cleaned = []
    seen = set()

    for c in codes:
        c = normalise_code(c.strip())
        if c and c not in seen:
            cleaned.append(c)
            seen.add(c)

    return cleaned if cleaned else None



def extract_fields(text):
    if pd.isna(text):
        return None, None, None

    text = str(text)

    # All codes anywhere
    codes = extract_clean_codes(text)

    # last classification occurrence in text
    classes = class_pattern.findall(text)
    classification = classes[-1].title() if classes else None

    # pick latest TL date if exists
    dates = date_pattern.findall(text)

    if dates:
        dates_parsed = parse_dates(dates)
        latest_date = max(dates_parsed) if dates_parsed else None
    else:
        latest_date = None

    return (
        ",".join(codes) if codes else None,
        classification,
        latest_date
    )


def add_latest_fields(df):
    out_codes = []
    out_class = []
    out_date = []

    for _, row in df.iterrows():

        text = row["Classification"]

        # ONLY skip extraction for row where it says not assessed
        if pd.isna(text) or re.search(r"\b(not\s+assessed|ignore)\b", str(text), re.IGNORECASE):
            out_codes.append(None)
            out_class.append(None)
            out_date.append(None)
            continue

        codes, cls, dt = extract_fields(text)

        out_codes.append(codes)
        out_class.append(cls)
        out_date.append(dt)

    df = df.copy()
    df["comment_on_classification"] = out_codes
    df["germline_classification"] = out_class
    df["date_last_evaluated"] = out_date

    return df


def extract_hgvsc(df):
    df = df.copy()
    df["hgvsc"] = df["Transcript"].fillna("") + ":" + df["Nucleotide pos"].fillna("") + df["Change"].fillna("")
    return df


@sleep_and_retry
@retry(
    stop=stop_after_attempt(5),
    wait=wait_exponential(multiplier=1, min=1, max=10),
)
@limits(calls=1, period=1)
def fetch_endpoint(server, request, content_type):
    """
    Query an endpoint and return the response

    Parameters
    ----------
    server : str
        the base URL of the server
    request : str
        the endpoint to query
    content_type : str
        the content type to be returned

    Returns
    -------
    response: dict
        the response from the server

    Raises
    ------
    Exception
        Raised when rate limit is hit
    """
    response = requests.get(server + request, headers={"Accept": content_type})

    if response.status_code == 429:  # 429 = Too Many Requests
        print("Rate limit hit. Sleeping then retrying...")
        time.sleep(0.6)
        raise Exception("Rate limit hit")  # Trigger retry

    # There are a couple of variants which trigger an internal error so print
    # and skip these
    if response.status_code == 500:  # Internal Server Error
        print(f"Skipping {request} due to server error (500).")
        return None

    if not response.ok:
        response.raise_for_status()
        sys.exit()

    if content_type == "application/json":
        return response.json()
    else:
        return response.text


def query_variant_with_vv(
    genome_build,
    variant_description,
    transcripts,
):
    """
    Query variant with VariantValidator.

    Parameters
    ----------
    genome_build : str
        genome build - can be "GRCh37", "GRCh38", "hg19" or "hg38"
    variant_description : str
        description of variant in form chr-pos-ref-alt
    transcripts : str
        transcript set

    Returns
    -------
    response : dict
        response from endpoint
    """
    response = fetch_endpoint(
        "https://rest.variantvalidator.org/",
        f"VariantValidator/variantvalidator/{genome_build}/{variant_description}/{transcripts}",
        "application/json",
    )

    return response


def find_resubmit_variant(response):
    """
    Look for a validation warning telling us the transcript-based
    description falls outside the reference sequence, and pull out the
    genomic (NC_...) description it suggests re-submitting instead.

    Parameters
    ----------
    response : dict
        response from endpoint

    Returns
    -------
    variant_description : str or None
        the NC_...:g.... description to re-query with, or None if no such
        warning is present
    """
    for key, value in response.items():
        if key in ("metadata", "flag") or not isinstance(value, dict):
            continue

        for warning in value.get("validation_warnings") or []:
            match = resubmit_pattern.search(warning)
            if match:
                return match.group(1)

    return None


def format_results(response, row_id, hgvsc):
    """
    Format the results from the API into a list with a dict for each
    annotation of a variant against a transcript

    Parameters
    ----------
    response : dict
        response from endpoint
    row_id: int
        ID of the row in inca

    Returns
    -------
    results : list
        list of dicts with variant, transcript, VV HGVSc and HGVSp
    """
    variant_keys = [
        k for k in response.keys() if k not in ("metadata", "flag")
    ]

    if not variant_keys:
        return None

    variant_key = variant_keys[0]
    vcf_coords = response[variant_key]["primary_assembly_loci"]["grch38"][
        "vcf"
    ]
    results = {
        "row_id": row_id,
        "input_hgvsc": hgvsc,
        "vv_hgvsc": variant_key,
        "vv_chrom": vcf_coords.get("chr"),
        "vv_pos": vcf_coords.get("pos"),
        "vv_ref": vcf_coords.get("ref"),
        "vv_alt": vcf_coords.get("alt"),
    }

    return results


def main():
    fh_df = pd.read_csv("FH_database_no_PID_with_fix.csv")

    df = add_latest_fields(fh_df)
    df = extract_hgvsc(df)
    df["germline_classification"] = (
        df["germline_classification"]
        .replace(r"(?i)\bvus\b", "Uncertain significance", regex=True)
    )
    df["id"] = df.index + 1

    vv_results = []

    for idx, row in tqdm(df.iterrows(), total=len(df)):
        hgvsc = row["hgvsc"]

        if pd.isna(hgvsc):
            continue  # skip missing

        try:
            response = query_variant_with_vv(
                genome_build="GRCh38",
                variant_description=hgvsc,
                transcripts="refseq_select",
            )
            time.sleep(0.6)

            if response is None:
                continue

            # If VV rejected the transcript-based description because it
            # falls outside the reference sequence, re-query using the
            # genomic NC_ variant description it suggests instead.
            resubmit_variant = find_resubmit_variant(response)

            if resubmit_variant:
                response = query_variant_with_vv(
                    genome_build="GRCh38",
                    variant_description=resubmit_variant,
                    transcripts="refseq_select",
                )
                time.sleep(0.6)

                if response is None:
                    continue

            # Each variant in response may have multiple transcripts
            results = format_results(response, row["id"], hgvsc)
            vv_results.append(results)

        except Exception as e:
            print(f"Error for {hgvsc}: {e}")
            continue

    # Convert to DataFrame
    validator_results = pd.DataFrame(vv_results)
    validator_results.to_csv("variant_validator_results.csv", index=False)

    merged = pd.merge(
        df,
        validator_results,
        left_on="id",
        right_on="row_id",
        how="left",
    )

    merged["vv_pos"] = pd.to_numeric(merged["vv_pos"], errors="coerce").astype(
        "Int64"
    )
    merged['specimen_id'] = merged['First seen by us in GM#'].str.findall(
        r'\b(?:SP-\d+R\d+|GM\d{2}\.\d{5})\b'
    ).str.join(',')
    merged.to_csv("fh_database_with_vv_results.csv", index=False)

if __name__ == "__main__":
    main()