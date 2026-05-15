from boxes_config import NODES
import sys
import re


# ---------- 工具 ----------
def compact(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.lower())


def split_header(header: str):
    s = header.lower()
    s = re.sub(r"[|#/\-_()\[\]:;,.]", " ", s)
    raw_segments = s.split()
    segments = [compact(seg) for seg in raw_segments if compact(seg)]
    return segments


# ---------- 分类 ----------
def classify_header(header: str, debug=False):
    segments = split_header(header)

    best_box = "Unknown"
    best_score = 0

    # 用于debug记录
    hit_info = {}

    for node_name, node_data in NODES.items():
        tokens = node_data.get("tokens", [])
        if not tokens:
            continue

        node_score = node_data.get("score", 0)
        score = 0
        hit_tokens = []

        for token in tokens:
            t = compact(token)
            if not t:
                continue

            for seg in segments:
                if t in seg and (len(t) > 3 or t == seg or seg.startswith(t)):
                    score += node_score
                    hit_tokens.append(token)
                    break

        if score > 0:
            hit_info[node_name] = (score, hit_tokens)

        if score > best_score or (
            score == best_score and score > 0
            and node_score > NODES.get(best_box, {}).get("score", 0)
        ):
            best_score = score
            best_box = node_name

    # ---------- debug打印 ----------
    if debug and len(hit_info) > 1:
        print("\n[DEBUG] Multiple box hits for header:")
        print(header)

        for box, (sc, toks) in hit_info.items():
            print(f"  {box}  score={sc}  tokens={toks}")

        print(f"  -> chosen: {best_box}\n")

    return best_box


# ---------- FASTA ----------
def classify_fasta(fasta_path: str, debug=False):
    total_headers = 0
    unknown_count = 0
    unknown_headers = []

    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                total_headers += 1
                header = line.strip()[1:]

                box = classify_header(header, debug=debug)

                if box == "Unknown":
                    unknown_count += 1
                    unknown_headers.append(header)

                print(f"{header}\t{box}")

    print(f"\n{'='*50}")
    print(f"Total TE headers:  {total_headers}")
    print(f"Unknown count:     {unknown_count}")
    print(f"Classified:        {total_headers - unknown_count}")
    print(f"Unknown rate:      {unknown_count / total_headers * 100:.2f}%" if total_headers else "")
    print(f"{'='*50}")

    if unknown_headers:
        print(f"\n--- Unknown TE headers ({unknown_count}) ---")
        for h in unknown_headers:
            print(f"  {h}")


# ---------- main ----------
if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python te_box_classifier.py input.fasta [--debug]")
        sys.exit(0)

    fasta_file = sys.argv[1]
    debug_flag = "--debug" in sys.argv

    classify_fasta(fasta_file, debug=debug_flag)
