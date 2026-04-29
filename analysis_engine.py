"""
analysis_engine.py
Tüm matematiksel hesaplamaların yapıldığı merkezi motor.
Adım 6: ORF tespiti ve protein analizi entegre edildi.
"""
from __future__ import annotations

import re
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import stats

from repeat_objects import RepeatRecord, RepeatType
from protein_analyzer import ProteinAnalyzer


CATEGORY_KEYWORDS = {
    "SINE":       ["alu", "mir", "flam", "fram", "bc200", "sine"],
    "LINE":       ["line", "l1", "l2", "cr1", "rt", "orf"],
    "LTR":        ["ltr", "herv", "erv", "the1", "mlt", "mer", "msta", "primerbinding"],
    "DNA_TE":     ["dna_", "tcmar", "hat", "piggybac", "helitron", "tigger",
                   "mariner", "charlie"],
    "Satellite":  ["satellite", "alphoid", "alpha_sat", "beta_sat", "hsat", "alr", "acro"],
    "Telomere":   ["telomer", "ttaggg", "subtelo", "tar1", "tj"],
    "Centromere": ["centromer", "cenp"],
    "rRNA":       ["rdna", "rrna", "18s", "28s", "5_8s", "its1", "its2", "5s"],
    "tRNA":       ["trna"],
    "Promoter":   ["tata", "caat", "gc_box", "cpg", "sp1", "ap1", "ap2", "nf-kb",
                   "creb", "p53", "ets", "mef2", "gata", "oct", "initiator", "dpe", "bre"],
    "CRISPR":     ["crispr", "pam"],
    "Disease":    ["fragilex", "huntington", "friedreich", "myotonic", "sca", "dm1",
                   "dm2", "fxtas", "epm1", "drpla", "c9orf72"],
    "Mobile":     ["target_site", "polya_tail", "polya_signal"],
    "Origin":     ["oric", "ars"],
    "Special":    ["kozak", "shine_dalgarno", "splice", "branch_point"],
    "Endonuclease": ["ecori_site", "hindiii_site", "bamhi_site", "pstI_site",
                     "sali_site", "xhoi_site", "noti_site", "sfii_site"],
}


def detect_motif_category(motif_name: str) -> str:
    name_lower = motif_name.lower()
    for category, keywords in CATEGORY_KEYWORDS.items():
        for kw in keywords:
            if kw in name_lower:
                return category
    return "Other"


class AnalysisEngine:

    def __init__(self, entropy_threshold=1.5, mismatch_threshold=0.10):
        self.entropy_threshold  = entropy_threshold
        self.mismatch_threshold = mismatch_threshold
        self.protein_analyzer   = ProteinAnalyzer()

    # ===================================================================
    # YARDIMCI
    # ===================================================================

    def hamming_ratio(self, a, b):
        n = min(len(a), len(b))
        if n == 0:
            return 1.0
        return float(np.sum(a[:n] != b[:n])) / n

    # ===================================================================
    # 1. SSR
    # ===================================================================

    def find_tandem_repeats(self, sequence, min_unit=1, max_unit=6, min_copies=3):
        repeats = []
        n = len(sequence)
        scan_step = 3 if n > 200_000 else 1
        for k in range(min_unit, max_unit + 1):
            i = 0
            while i <= n - k * min_copies:
                unit = sequence[i:i+k]; j = i+k; copies = 1
                while j+k <= n:
                    if self.hamming_ratio(unit, sequence[j:j+k]) <= self.mismatch_threshold:
                        copies += 1; j += k
                    else:
                        break
                if copies >= min_copies:
                    repeats.append(RepeatRecord(
                        repeat_type=RepeatType.SSR, start_pos=i, end_pos=j,
                        sequence="".join(sequence[i:j].tolist()),
                        unit="".join(unit.tolist()), copies=float(copies)))
                    i = j
                else:
                    i += scan_step
        return self._merge_overlapping(repeats)

    # ===================================================================
    # 2. MİNİSATELLİT
    # ===================================================================

    def find_minisatellites(self, sequence, min_unit=10, max_unit=50, min_copies=2):
        repeats = []
        n = len(sequence)
        k_values = [10, 15, 20, 30, 50]
        k_values = [k for k in k_values if min_unit <= k <= min(max_unit, n // 2)]
        for k in k_values:
            i = 0
            while i <= n - k * min_copies:
                unit = sequence[i:i+k]; j = i+k; copies = 1
                while j+k <= n:
                    if self.hamming_ratio(unit, sequence[j:j+k]) <= self.mismatch_threshold:
                        copies += 1; j += k
                    else:
                        break
                if copies >= min_copies:
                    repeats.append(RepeatRecord(
                        repeat_type=RepeatType.MINISATELLITE, start_pos=i, end_pos=j,
                        sequence="".join(sequence[i:j].tolist()),
                        unit="".join(unit.tolist()), copies=float(copies)))
                    i = j
                else:
                    i += 1
        return self._merge_overlapping(repeats)

    # ===================================================================
    # 3. LCR
    # ===================================================================

    def shannon_entropy(self, window):
        n = len(window)
        if n == 0:
            return 0.0
        _, counts = np.unique(window, return_counts=True)
        probs = counts / n
        return float(-np.sum(probs * np.log2(probs + 1e-12)))

    def entropy_profile(self, sequence, window_size=50, step=10):
        n = len(sequence); positions = []; entropies = []
        for i in range(0, n - window_size, step):
            h = self.shannon_entropy(sequence[i:i+window_size])
            positions.append(i + window_size // 2)
            entropies.append(h)
        return np.array(positions), np.array(entropies)

    def find_lcr_regions(self, sequence, window_size=50, step=10):
        lcrs = []; n = len(sequence); lcr_start = None
        for i in range(0, n - window_size, step):
            h = self.shannon_entropy(sequence[i:i+window_size])
            if h < self.entropy_threshold:
                if lcr_start is None:
                    lcr_start = i
            else:
                if lcr_start is not None:
                    end = i + window_size
                    seg = sequence[lcr_start:end]
                    lcrs.append(RepeatRecord(
                        repeat_type=RepeatType.LCR, start_pos=lcr_start, end_pos=end,
                        sequence="".join(seg.tolist()),
                        entropy=self.shannon_entropy(seg)))
                    lcr_start = None
        if lcr_start is not None:
            seg = sequence[lcr_start:]
            lcrs.append(RepeatRecord(
                repeat_type=RepeatType.LCR, start_pos=lcr_start, end_pos=n,
                sequence="".join(seg.tolist()),
                entropy=self.shannon_entropy(seg)))
        return lcrs

    # ===================================================================
    # 4. INTERSPERSED
    # ===================================================================

    def find_interspersed_repeats(self, sequence_str, motifs):
        if not motifs:
            return []
        try:
            results = self._search_ahocorasick(sequence_str, motifs)
        except ImportError:
            results = self._search_regex(sequence_str, motifs)
        for r in results:
            if r.motif_name:
                r.motif_category = detect_motif_category(r.motif_name)
        return results

    def _search_ahocorasick(self, seq, motifs):
        import ahocorasick
        A = ahocorasick.Automaton()
        for name, pattern in motifs.items():
            if name.startswith("_"):
                continue
            if any(c not in "ACGT" for c in pattern.upper()):
                continue
            A.add_word(pattern.upper(), (name, pattern.upper()))
        A.make_automaton()
        repeats = []
        for end_idx, (name, pattern) in A.iter(seq.upper()):
            start_idx = end_idx - len(pattern) + 1
            repeats.append(RepeatRecord(
                repeat_type=RepeatType.INTERSPERSED, start_pos=start_idx,
                end_pos=end_idx + 1, sequence=seq[start_idx:end_idx+1],
                motif_name=name))
        iupac_motifs = {n: p for n, p in motifs.items()
                        if not n.startswith("_")
                        and any(c not in "ACGT" for c in p.upper())}
        if iupac_motifs:
            repeats.extend(self._search_regex_iupac(seq, iupac_motifs))
        return repeats

    def _search_regex(self, seq, motifs):
        repeats = []
        for name, pattern in motifs.items():
            if name.startswith("_"):
                continue
            try:
                if any(c not in "ACGT" for c in pattern.upper()):
                    rx = re.compile(self._iupac_to_regex(pattern.upper()))
                else:
                    rx = re.compile(re.escape(pattern.upper()))
                for m in rx.finditer(seq.upper()):
                    repeats.append(RepeatRecord(
                        repeat_type=RepeatType.INTERSPERSED, start_pos=m.start(),
                        end_pos=m.end(), sequence=m.group(), motif_name=name))
            except re.error:
                continue
        return repeats

    def _search_regex_iupac(self, seq, motifs):
        repeats = []
        for name, pattern in motifs.items():
            try:
                rx = re.compile(self._iupac_to_regex(pattern.upper()))
                for m in rx.finditer(seq.upper()):
                    repeats.append(RepeatRecord(
                        repeat_type=RepeatType.INTERSPERSED, start_pos=m.start(),
                        end_pos=m.end(), sequence=m.group(), motif_name=name))
            except re.error:
                continue
        return repeats

    def _iupac_to_regex(self, pattern):
        iupac_map = {
            'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T',
            'R': '[AG]', 'Y': '[CT]', 'S': '[GC]', 'W': '[AT]',
            'K': '[GT]', 'M': '[AC]',
            'B': '[CGT]', 'D': '[AGT]', 'H': '[ACT]', 'V': '[ACG]',
            'N': '[ACGT]',
        }
        return "".join(iupac_map.get(c, c) for c in pattern)

    # ===================================================================
    # 5. İSTATİSTİK
    # ===================================================================

    def calculate_statistical_significance(self, repeats, sequence_len, gc_content):
        at_prob = (1.0 - gc_content) / 2.0
        gc_prob = gc_content / 2.0
        for repeat in repeats:
            if repeat.repeat_type not in (RepeatType.SSR, RepeatType.MINISATELLITE):
                continue
            unit = repeat.unit or ""
            if not unit:
                continue
            p_unit = 1.0
            for base in unit.upper():
                p_unit *= gc_prob if base in ("G", "C") else at_prob
            copies    = int(repeat.copies or 2)
            n_windows = max(1, sequence_len - len(unit) * copies + 1)
            lam       = max(n_windows * (p_unit ** copies), 1e-12)
            sigma     = max(np.sqrt(lam), 1e-12)
            z         = (1.0 - lam) / sigma
            p         = float(2.0 * stats.norm.sf(abs(z)))
            repeat.z_score = round(float(z), 4)
            repeat.p_value = p
        return repeats

    # ===================================================================
    # ADIM 1 — INVERTED REPEAT
    # ===================================================================

    def reverse_complement(self, sequence):
        comp_map = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
        complemented = np.array([comp_map.get(b, 'A') for b in sequence], dtype='U1')
        return complemented[::-1]

    def find_inverted_repeats(self, sequence, min_arm=6, max_arm=30,
                              max_spacer=15, mismatch_tolerance=0.15):
        repeats = []; n = len(sequence)
        for arm_len in range(min_arm, min(max_arm + 1, n // 2)):
            i = 0
            while i <= n - 2 * arm_len:
                left_arm = sequence[i:i+arm_len]
                left_rc  = self.reverse_complement(left_arm)
                found = False
                for spacer in range(0, max_spacer + 1):
                    right_start = i + arm_len + spacer
                    right_end   = right_start + arm_len
                    if right_end > n:
                        break
                    right_arm = sequence[right_start:right_end]
                    distance  = self.hamming_ratio(left_rc, right_arm)
                    if distance <= mismatch_tolerance:
                        repeats.append(RepeatRecord(
                            repeat_type=RepeatType.INVERTED, start_pos=i, end_pos=right_end,
                            sequence="".join(sequence[i:right_end].tolist()),
                            unit="".join(left_arm.tolist()), copies=2.0,
                            hamming_score=round(distance, 4)))
                        i = right_end; found = True
                        break
                if not found:
                    i += 1
        return self._merge_overlapping(repeats)

    # ===================================================================
    # ADIM 2 — PALİNDROM
    # ===================================================================

    def is_palindrome(self, sequence, tolerance=0.0):
        rc = self.reverse_complement(sequence)
        return self.hamming_ratio(sequence, rc) <= tolerance

    def find_palindromes(self, sequence, min_length=4, max_length=20,
                         max_spacer=8, mismatch_tolerance=0.10):
        repeats = []; n = len(sequence)
        for length in range(min_length, min(max_length + 1, n + 1)):
            for i in range(0, n - length + 1):
                window   = sequence[i:i+length]
                rc       = self.reverse_complement(window)
                distance = self.hamming_ratio(window, rc)
                if distance <= mismatch_tolerance:
                    seq_str = "".join(window.tolist())
                    repeats.append(RepeatRecord(
                        repeat_type=RepeatType.PALINDROME, start_pos=i,
                        end_pos=i + length, sequence=seq_str, unit=seq_str,
                        hamming_score=round(distance, 4),
                        arm_length=length // 2, spacer_len=0, copies=1.0))
        for arm_len in range(min_length // 2, max_length // 2 + 1):
            for i in range(0, n - 2 * arm_len):
                left_arm = sequence[i:i+arm_len]
                left_rc  = self.reverse_complement(left_arm)
                for spacer in range(1, max_spacer + 1):
                    right_start = i + arm_len + spacer
                    right_end   = right_start + arm_len
                    if right_end > n:
                        break
                    right_arm = sequence[right_start:right_end]
                    distance  = self.hamming_ratio(left_rc, right_arm)
                    if distance <= mismatch_tolerance:
                        repeats.append(RepeatRecord(
                            repeat_type=RepeatType.PALINDROME, start_pos=i,
                            end_pos=right_end,
                            sequence="".join(sequence[i:right_end].tolist()),
                            unit="".join(left_arm.tolist()),
                            hamming_score=round(distance, 4),
                            arm_length=arm_len, spacer_len=spacer, copies=1.0))
                        break
        return self._merge_overlapping(repeats)

    def find_restriction_sites(self, sequence_str):
        RESTRICTION_SITES = {
            "EcoRI": "GAATTC", "HindIII": "AAGCTT", "BamHI": "GGATCC",
            "SalI": "GTCGAC", "XhoI": "CTCGAG", "NcoI": "CCATGG",
            "SmaI": "CCCGGG", "KpnI": "GGTACC", "EcoRV": "GATATC",
            "ClaI": "ATCGAT", "NotI": "GCGGCCGC", "PstI": "CTGCAG",
            "SphI": "GCATGC", "XbaI": "TCTAGA",
        }
        repeats = []; seq_upper = sequence_str.upper()
        for enzyme, site in RESTRICTION_SITES.items():
            for m in re.compile(re.escape(site)).finditer(seq_upper):
                repeats.append(RepeatRecord(
                    repeat_type=RepeatType.PALINDROME, start_pos=m.start(),
                    end_pos=m.end(), sequence=m.group(), unit=site,
                    motif_name=f"RE:{enzyme}", motif_category="Endonuclease",
                    hamming_score=0.0,
                    arm_length=len(site) // 2, spacer_len=0, copies=1.0))
        return repeats

    # ===================================================================
    # ADIM 3 — DISPERSED
    # ===================================================================

    def _build_kmer_index(self, sequence, k, step=1):
        index = defaultdict(list)
        n = len(sequence)
        for i in range(0, n - k + 1, step):
            kmer = "".join(sequence[i:i+k].tolist())
            index[kmer].append(i)
        return index

    def _extend_seed(self, sequence, pos_a, pos_b, seed_len,
                     max_mismatch_rate, max_extend):
        n = len(sequence)
        ext_right = 0; mismatch = 0
        while (pos_a + seed_len + ext_right < n
               and pos_b + seed_len + ext_right < n
               and ext_right < max_extend):
            ba = sequence[pos_a + seed_len + ext_right]
            bb = sequence[pos_b + seed_len + ext_right]
            if ba != bb:
                mismatch += 1
                if mismatch / (seed_len + ext_right + 1) > max_mismatch_rate:
                    break
            ext_right += 1
        ext_left = 0
        while (pos_a - ext_left - 1 >= 0 and pos_b - ext_left - 1 >= 0
               and ext_left < max_extend):
            ba = sequence[pos_a - ext_left - 1]
            bb = sequence[pos_b - ext_left - 1]
            if ba != bb:
                mismatch += 1
                if mismatch / (seed_len + ext_right + ext_left + 1) > max_mismatch_rate:
                    break
            ext_left += 1
        total_len = seed_len + ext_right + ext_left
        identity  = 1.0 - (mismatch / max(total_len, 1))
        return (pos_a - ext_left, pos_a + seed_len + ext_right,
                pos_b - ext_left, pos_b + seed_len + ext_right,
                round(identity * 100, 2))

    def find_dispersed_repeats(self, sequence, kmer_size=12, min_identity=0.80,
                               min_length=50, min_distance=500,
                               max_extend=200, sampling_step=5):
        repeats = []; n = len(sequence)
        max_mismatch_rate = 1.0 - min_identity
        if n < min_length * 2:
            return repeats
        index = self._build_kmer_index(sequence, kmer_size, step=sampling_step)
        seen_pairs = set()
        for kmer, positions in index.items():
            if len(positions) < 2 or len(positions) > 50:
                continue
            for i in range(len(positions)):
                for j in range(i + 1, len(positions)):
                    pos_a = positions[i]; pos_b = positions[j]
                    if abs(pos_b - pos_a) < min_distance:
                        continue
                    pair_key = (min(pos_a, pos_b), max(pos_a, pos_b))
                    if pair_key in seen_pairs:
                        continue
                    seen_pairs.add(pair_key)
                    sa, ea, sb, eb, identity = self._extend_seed(
                        sequence, pos_a, pos_b, kmer_size,
                        max_mismatch_rate, max_extend)
                    block_len = ea - sa
                    if block_len < min_length or identity < min_identity * 100:
                        continue
                    if sb < ea and eb > sa:
                        continue
                    repeats.append(RepeatRecord(
                        repeat_type=RepeatType.DISPERSED, start_pos=sa, end_pos=ea,
                        sequence="".join(sequence[sa:ea].tolist()),
                        partner_start=sb, partner_end=eb,
                        identity=identity, copies=2.0,
                        motif_name=f"Partner@{sb}-{eb}"))
        return self._merge_overlapping(repeats)

    # ===================================================================
    # ADIM 4 — SEGMENTAL
    # ===================================================================

    def find_segmental_duplications(self, sequence, kmer_size=20,
                                    min_identity=0.90, min_length=1000,
                                    min_distance=10000, seed_chain_gap=500,
                                    sampling_step=20):
        repeats = []; n = len(sequence)
        if n < min_length * 2 + min_distance:
            return repeats
        max_mismatch_rate = 1.0 - min_identity
        index = self._build_kmer_index(sequence, kmer_size, step=sampling_step)
        diagonals = defaultdict(list)
        for kmer, positions in index.items():
            if len(positions) < 2 or len(positions) > 30:
                continue
            for i in range(len(positions)):
                for j in range(i + 1, len(positions)):
                    pos_a, pos_b = positions[i], positions[j]
                    if pos_b - pos_a < min_distance:
                        continue
                    offset = pos_b - pos_a
                    diagonals[offset].append((pos_a, pos_b))
        seen_blocks = set()
        for offset, seeds in diagonals.items():
            if len(seeds) < 2:
                continue
            seeds.sort(key=lambda x: x[0])
            chain_start_a = seeds[0][0]; chain_start_b = seeds[0][1]
            chain_end_a   = seeds[0][0] + kmer_size
            chain_end_b   = seeds[0][1] + kmer_size
            for k in range(1, len(seeds)):
                cur_a, cur_b = seeds[k]
                gap = cur_a - chain_end_a
                if 0 <= gap <= seed_chain_gap:
                    chain_end_a = cur_a + kmer_size
                    chain_end_b = cur_b + kmer_size
                else:
                    self._evaluate_chain(
                        sequence, chain_start_a, chain_end_a,
                        chain_start_b, chain_end_b,
                        min_length, min_identity, max_mismatch_rate,
                        seen_blocks, repeats)
                    chain_start_a = cur_a; chain_start_b = cur_b
                    chain_end_a   = cur_a + kmer_size
                    chain_end_b   = cur_b + kmer_size
            self._evaluate_chain(
                sequence, chain_start_a, chain_end_a,
                chain_start_b, chain_end_b,
                min_length, min_identity, max_mismatch_rate,
                seen_blocks, repeats)
        return self._merge_overlapping(repeats)

    def _evaluate_chain(self, sequence, sa, ea, sb, eb,
                        min_length, min_identity, max_mismatch_rate,
                        seen_blocks, repeats):
        block_len = ea - sa
        if block_len < min_length:
            return
        key = (sa, ea, sb, eb)
        if key in seen_blocks:
            return
        seen_blocks.add(key)
        block_a = sequence[sa:ea]
        block_b = sequence[sb:min(eb, len(sequence))]
        mn = min(len(block_a), len(block_b))
        if mn < min_length:
            return
        mismatches = int(np.sum(block_a[:mn] != block_b[:mn]))
        identity   = 1.0 - (mismatches / mn)
        if identity < min_identity:
            return
        repeats.append(RepeatRecord(
            repeat_type   = RepeatType.SEGMENTAL,
            start_pos     = sa, end_pos = ea,
            sequence      = "".join(block_a.tolist()),
            partner_start = sb, partner_end = sb + mn,
            identity      = round(identity * 100, 2),
            copies        = 2.0,
            motif_name    = f"SegDup@{sb}-{sb + mn}"))

    # ===================================================================
    # ADIM 6 — ORF / PROTEİN ANALİZİ
    # ===================================================================

    def find_orfs(
        self,
        sequence_str:  str,
        min_aa_length: int  = 50,
        require_start: bool = True,
        both_strands:  bool = True,
    ) -> List[RepeatRecord]:
        """
        ProteinAnalyzer ile 6-frame ORF taraması yapar ve her ORF için
        protein özelliklerini hesaplar.

        Çıktı: RepeatRecord listesi (repeat_type=ORF).
            * frame, strand, protein_seq, protein_length
            * mol_weight, pI, gravy, aa_composition

        Algoritma özet:
          1. (+) zincir için frame 0/1/2 → ATG…STOP arası bul
          2. (-) zincir için ters tamamlayıcı al → aynı işlem
          3. Her bulunan ORF'yi proteine çevir
          4. Mol. ağırlığı, pI, GRAVY hesapla
          5. RepeatRecord olarak döndür
        """
        orf_dicts = self.protein_analyzer.find_orfs(
            sequence_str,
            min_aa_length = min_aa_length,
            require_start = require_start,
            both_strands  = both_strands,
        )

        records: List[RepeatRecord] = []
        for orf in orf_dicts:
            props = self.protein_analyzer.analyze_protein(orf['protein_seq'])
            records.append(RepeatRecord(
                repeat_type    = RepeatType.ORF,
                start_pos      = orf['start'],
                end_pos        = orf['end'],
                sequence       = orf['dna_seq'],
                frame          = orf['frame'],
                strand         = orf['strand'],
                protein_seq    = orf['protein_seq'],
                protein_length = props['length'],
                mol_weight     = props['mol_weight'],
                pI             = props['pI'],
                gravy          = props['gravy'],
                aa_composition = props['aa_composition'],
                motif_name     = f"ORF_{orf['strand']}{abs(orf['frame'])}_{orf['aa_length']}aa",
            ))

        return records

    def aggregate_aa_composition(
        self, orfs: List[RepeatRecord]
    ) -> Dict[str, int]:
        """Tüm ORF'lerin aminoasit sayımlarını birleştirir."""
        total: Dict[str, int] = {}
        for orf in orfs:
            if orf.aa_composition:
                for aa, count in orf.aa_composition.items():
                    total[aa] = total.get(aa, 0) + count
        return total

    def aggregate_codon_usage(self, orfs: List[RepeatRecord]) -> Dict[str, int]:
        """Tüm ORF'ler için kodon kullanım frekanslarını topla."""
        total: Dict[str, int] = {}
        for orf in orfs:
            usage = self.protein_analyzer.codon_usage(orf.sequence, frame=0)
            for codon, count in usage.items():
                total[codon] = total.get(codon, 0) + count
        return total

    # ===================================================================
    # YARDIMCI
    # ===================================================================

    def _merge_overlapping(self, records):
        if not records:
            return records
        records.sort(key=lambda r: (r.repeat_type.value, r.start_pos))
        merged = [records[0]]
        for rec in records[1:]:
            last = merged[-1]
            if (rec.repeat_type == last.repeat_type
                    and rec.start_pos < last.end_pos):
                if rec.end_pos > last.end_pos:
                    last.end_pos = rec.end_pos
            else:
                merged.append(rec)
        return merged

    def calculate_gc_content(self, sequence):
        if len(sequence) == 0:
            return 0.5
        gc = int(np.sum((sequence == "G") | (sequence == "C")))
        return gc / len(sequence)
