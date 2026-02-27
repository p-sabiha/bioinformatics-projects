"""
Problem 99: Debug Incorrect Biological Results

Common pitfalls and bugs in bioinformatics Python code, with
examples of what goes wrong and how to fix it.

Each section shows: broken code -> what's wrong -> fixed code.
"""


def demo_bug_1_case_sensitivity():
    """Bug: Case sensitivity in sequence comparison.

    DNA sequences from different sources may use mixed case.
    Forgetting to normalize case leads to missed matches.
    """
    print("=== Bug 1: Case Sensitivity ===")

    seq_from_file = "atgcgatcga"
    seq_from_user = "ATGCGATCGA"

    # BROKEN: direct comparison fails
    broken_result = seq_from_file == seq_from_user
    print(f"  BROKEN: '{seq_from_file}' == '{seq_from_user}' -> {broken_result}")

    # FIXED: normalize case first
    fixed_result = seq_from_file.upper() == seq_from_user.upper()
    print(f"  FIXED:  .upper() comparison -> {fixed_result}")


def demo_bug_2_off_by_one():
    """Bug: Off-by-one errors in codon extraction.

    When translating DNA, the reading frame matters.
    range(0, len(seq), 3) is correct, but indexing can go wrong.
    """
    print("\n=== Bug 2: Off-by-One in Codon Reading ===")

    seq = "ATGAAATTTGGG"  # 4 codons

    # BROKEN: wrong range causes index error or missed last codon
    print("  BROKEN (range stops too early):")
    broken_codons = []
    for i in range(0, len(seq) - 3, 3):  # Bug: -3 instead of -2
        broken_codons.append(seq[i:i+3])
    print(f"    Codons: {broken_codons}  (missing last codon!)")

    # FIXED: correct range
    print("  FIXED:")
    fixed_codons = []
    for i in range(0, len(seq) - 2, 3):
        fixed_codons.append(seq[i:i+3])
    print(f"    Codons: {fixed_codons}  (all 4 codons)")


def demo_bug_3_mutable_default():
    """Bug: Mutable default argument accumulates across calls.

    A classic Python gotcha that causes data leakage between function calls.
    """
    print("\n=== Bug 3: Mutable Default Argument ===")

    # BROKEN: default list is shared across all calls
    def add_variant_broken(variant: str, variant_list: list = []) -> list:
        variant_list.append(variant)
        return variant_list

    result1 = add_variant_broken("rs123")
    result2 = add_variant_broken("rs456")
    print(f"  BROKEN: call1={result1}, call2={result2}")
    print(f"    Both return same list! call1 is call2: {result1 is result2}")

    # FIXED: use None as default
    def add_variant_fixed(variant: str, variant_list: list = None) -> list:
        if variant_list is None:
            variant_list = []
        variant_list.append(variant)
        return variant_list

    result3 = add_variant_fixed("rs123")
    result4 = add_variant_fixed("rs456")
    print(f"  FIXED:  call1={result3}, call2={result4}")


def demo_bug_4_integer_division():
    """Bug: Integer division truncates GC content to 0.

    In Python 3, / gives float division, but if you accidentally
    use // or have integer-only logic, results become wrong.
    """
    print("\n=== Bug 4: Integer Division ===")

    seq = "ATGCGC"
    gc_count = sum(1 for b in seq if b in "GC")
    total = len(seq)

    # BROKEN: using // instead of /
    broken_gc = gc_count // total
    print(f"  BROKEN (//): GC = {gc_count} // {total} = {broken_gc}")

    # FIXED: use /
    fixed_gc = gc_count / total
    print(f"  FIXED  (/) : GC = {gc_count} / {total} = {fixed_gc:.4f}")


def demo_bug_5_reverse_complement():
    """Bug: Forgetting to reverse after complementing.

    Complement alone is NOT reverse complement.
    This is one of the most common bioinformatics bugs.
    """
    print("\n=== Bug 5: Complement vs Reverse Complement ===")

    seq = "ATGCGA"
    complement_map = str.maketrans("ACGT", "TGCA")

    # BROKEN: complement without reversing
    broken = seq.translate(complement_map)
    print(f"  BROKEN (complement only): {seq} -> {broken}")

    # FIXED: complement AND reverse
    fixed = seq.translate(complement_map)[::-1]
    print(f"  FIXED  (reverse comp):    {seq} -> {fixed}")


def demo_bug_6_1based_vs_0based():
    """Bug: Mixing 1-based (VCF/GFF) and 0-based (BED/Python) coordinates.

    VCF positions are 1-based, Python strings are 0-based.
    """
    print("\n=== Bug 6: 1-Based vs 0-Based Coordinates ===")

    reference = "ATGCGATCGA"
    vcf_pos = 5  # 1-based: the 5th base = 'G'

    # BROKEN: using VCF position directly as Python index
    broken_base = reference[vcf_pos]
    print(f"  BROKEN: reference[{vcf_pos}] = '{broken_base}' (actually the 6th base)")

    # FIXED: convert 1-based to 0-based
    fixed_base = reference[vcf_pos - 1]
    print(f"  FIXED:  reference[{vcf_pos}-1] = '{fixed_base}' (correct 5th base)")


def demo_bug_7_shallow_copy():
    """Bug: Shallow copy causes unintended data sharing.

    When copying variant records, a shallow copy shares nested objects.
    """
    print("\n=== Bug 7: Shallow vs Deep Copy ===")

    import copy

    original = {
        "gene": "TP53",
        "variants": [{"pos": 100, "alt": "A"}, {"pos": 200, "alt": "G"}],
    }

    # BROKEN: shallow copy shares the variants list
    broken_copy = dict(original)
    broken_copy["variants"].append({"pos": 300, "alt": "T"})
    print(f"  BROKEN: original variants count = {len(original['variants'])}")
    print(f"    (should be 2, but mutation leaked!)")

    # Reset
    original["variants"] = [{"pos": 100, "alt": "A"}, {"pos": 200, "alt": "G"}]

    # FIXED: deep copy
    fixed_copy = copy.deepcopy(original)
    fixed_copy["variants"].append({"pos": 300, "alt": "T"})
    print(f"  FIXED:  original variants count = {len(original['variants'])}")
    print(f"          copy variants count = {len(fixed_copy['variants'])}")


def demo_bug_8_stop_codon():
    """Bug: Not handling stop codons during translation.

    Translation should stop at the first stop codon, not continue.
    """
    print("\n=== Bug 8: Ignoring Stop Codons ===")

    codon_table = {
        "ATG": "M", "AAA": "K", "GCT": "A",
        "TAA": "*", "TAG": "*", "TGA": "*",
        "TTT": "F",
    }
    seq = "ATGAAAGCTTAATTT"

    # BROKEN: translate without checking for stop
    broken_protein = ""
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        broken_protein += codon_table.get(codon, "?")
    print(f"  BROKEN: {seq} -> '{broken_protein}' (includes stop and beyond)")

    # FIXED: stop at stop codon
    fixed_protein = ""
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        aa = codon_table.get(codon, "?")
        if aa == "*":
            break
        fixed_protein += aa
    print(f"  FIXED:  {seq} -> '{fixed_protein}' (stops correctly)")


def demo_bug_9_file_not_stripped():
    """Bug: Not stripping whitespace from file lines.

    File lines often have trailing newlines or spaces that break comparisons.
    """
    print("\n=== Bug 9: Whitespace in File Data ===")

    # Simulating lines read from a file
    file_lines = ["BRCA1\n", "TP53\n", "EGFR\n"]
    query = "TP53"

    # BROKEN: comparing without strip
    broken_match = query in file_lines
    print(f"  BROKEN: '{query}' in {file_lines} -> {broken_match}")

    # FIXED: strip each line
    clean_lines = [line.strip() for line in file_lines]
    fixed_match = query in clean_lines
    print(f"  FIXED:  '{query}' in {clean_lines} -> {fixed_match}")


def demo_bug_10_empty_sequence():
    """Bug: Division by zero on empty sequences.

    Empty strings from malformed files cause ZeroDivisionError.
    """
    print("\n=== Bug 10: Empty Sequence Handling ===")

    def gc_content_broken(seq: str) -> float:
        gc = sum(1 for b in seq if b in "GC")
        return gc / len(seq)  # ZeroDivisionError if seq is ""

    def gc_content_fixed(seq: str) -> float:
        if not seq:
            return 0.0
        gc = sum(1 for b in seq.upper() if b in "GC")
        return gc / len(seq)

    # BROKEN
    try:
        result = gc_content_broken("")
    except ZeroDivisionError as e:
        print(f"  BROKEN: gc_content('') -> ZeroDivisionError: {e}")

    # FIXED
    result = gc_content_fixed("")
    print(f"  FIXED:  gc_content('') -> {result}")


if __name__ == "__main__":
    print("COMMON BIOINFORMATICS PYTHON BUGS")
    print("=" * 50)

    demo_bug_1_case_sensitivity()
    demo_bug_2_off_by_one()
    demo_bug_3_mutable_default()
    demo_bug_4_integer_division()
    demo_bug_5_reverse_complement()
    demo_bug_6_1based_vs_0based()
    demo_bug_7_shallow_copy()
    demo_bug_8_stop_codon()
    demo_bug_9_file_not_stripped()
    demo_bug_10_empty_sequence()

    print("\n" + "=" * 50)
    print("SUMMARY: Top debugging tips for bioinformatics")
    print("  1. Always .upper() sequences before comparison")
    print("  2. Check range bounds carefully (off-by-one)")
    print("  3. Never use mutable defaults (list, dict)")
    print("  4. Use / not // for fractions")
    print("  5. Reverse complement = complement + reverse")
    print("  6. Convert 1-based coords to 0-based for Python")
    print("  7. Use copy.deepcopy() for nested structures")
    print("  8. Handle stop codons in translation")
    print("  9. Always .strip() lines read from files")
    print(" 10. Guard against empty input (len=0)")
