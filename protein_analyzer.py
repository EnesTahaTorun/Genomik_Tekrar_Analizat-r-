"""
protein_analyzer.py
DNA → mRNA → Protein çeviri ve protein özellikleri analizi.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple
import numpy as np


# ──────────────────────────────────────────────────────────────────────────
# STANDART GENETİK KOD (Tablo 1: Standart Genetik Kod)
# ──────────────────────────────────────────────────────────────────────────
GENETIC_CODE: Dict[str, str] = {
    # Phenylalanine (F)
    'TTT': 'F', 'TTC': 'F',
    # Leucine (L)
    'TTA': 'L', 'TTG': 'L', 'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    # Isoleucine (I)
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I',
    # Methionine (M) - START KODON
    'ATG': 'M',
    # Valine (V)
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    # Serine (S)
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S', 'AGT': 'S', 'AGC': 'S',
    # Proline (P)
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    # Threonine (T)
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    # Alanine (A)
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    # Tyrosine (Y)
    'TAT': 'Y', 'TAC': 'Y',
    # Histidine (H)
    'CAT': 'H', 'CAC': 'H',
    # Glutamine (Q)
    'CAA': 'Q', 'CAG': 'Q',
    # Asparagine (N)
    'AAT': 'N', 'AAC': 'N',
    # Lysine (K)
    'AAA': 'K', 'AAG': 'K',
    # Aspartate (D)
    'GAT': 'D', 'GAC': 'D',
    # Glutamate (E)
    'GAA': 'E', 'GAG': 'E',
    # Cysteine (C)
    'TGT': 'C', 'TGC': 'C',
    # Tryptophan (W)
    'TGG': 'W',
    # Arginine (R)
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R', 'AGA': 'R', 'AGG': 'R',
    # Glycine (G)
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
    # STOP kodonları
    'TAA': '*', 'TAG': '*', 'TGA': '*',
}

START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}

# Aminoasit tek harf → 3 harf → tam ad
AA_NAMES: Dict[str, Tuple[str, str]] = {
    'A': ('Ala', 'Alanin'),         'R': ('Arg', 'Arginin'),
    'N': ('Asn', 'Asparagin'),      'D': ('Asp', 'Aspartik asit'),
    'C': ('Cys', 'Sistein'),        'E': ('Glu', 'Glutamik asit'),
    'Q': ('Gln', 'Glutamin'),       'G': ('Gly', 'Glisin'),
    'H': ('His', 'Histidin'),       'I': ('Ile', 'İzolösin'),
    'L': ('Leu', 'Lösin'),          'K': ('Lys', 'Lizin'),
    'M': ('Met', 'Metiyonin'),      'F': ('Phe', 'Fenilalanin'),
    'P': ('Pro', 'Prolin'),         'S': ('Ser', 'Serin'),
    'T': ('Thr', 'Treonin'),        'W': ('Trp', 'Triptofan'),
    'Y': ('Tyr', 'Tirozin'),        'V': ('Val', 'Valin'),
}

# Aminoasit ortalama monoizotopik kütleler (Da, su kaybı çıkarılmış)
AA_WEIGHTS: Dict[str, float] = {
    'A': 71.0788,  'R': 156.1875, 'N': 114.1038, 'D': 115.0886,
    'C': 103.1388, 'E': 129.1155, 'Q': 128.1307, 'G': 57.0519,
    'H': 137.1411, 'I': 113.1594, 'L': 113.1594, 'K': 128.1741,
    'M': 131.1926, 'F': 147.1766, 'P': 97.1167,  'S': 87.0782,
    'T': 101.1051, 'W': 186.2132, 'Y': 163.1760, 'V': 99.1326,
}
WATER_MASS = 18.01528

# Kyte-Doolittle hidrofobiklik skalası (GRAVY hesabı için)
HYDROPATHY: Dict[str, float] = {
    'A':  1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C':  2.5,
    'E': -3.5, 'Q': -3.5, 'G': -0.4, 'H': -3.2, 'I':  4.5,
    'L':  3.8, 'K': -3.9, 'M':  1.9, 'F':  2.8, 'P': -1.6,
    'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V':  4.2,
}

# pKa değerleri — izoelektrik nokta hesabı için (Lehninger)
PKA_SIDE_CHAIN = {
    'C': 8.18, 'D': 3.65, 'E': 4.25, 'H': 6.00,
    'K': 10.53, 'R': 12.48, 'Y': 10.07,
}
PKA_N_TERM = 9.69
PKA_C_TERM = 2.34

# Pozitif/negatif yüklü aminoasitler
POSITIVE_AA = {'K', 'R', 'H'}
NEGATIVE_AA = {'D', 'E'}


class ProteinAnalyzer:
    """DNA çevirisi ve protein özellikleri hesaplayıcı."""

    # ──────────────────────────────────────────────────────────────────
    # DNA → PROTEİN ÇEVİRİSİ
    # ──────────────────────────────────────────────────────────────────

    def reverse_complement_str(self, seq: str) -> str:
        """String DNA dizisinin ters tamamlayıcısını döndürür."""
        comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',
                'N': 'N'}
        return "".join(comp.get(b, 'N') for b in reversed(seq))

    def translate(self, dna: str, frame: int = 0) -> str:
        """
        DNA dizisini belirli bir frame'de protein dizisine çevirir.

        frame: 0, 1 veya 2 — çeviriye başlanacak ofset.
        Stop kodonu '*' karakteriyle gösterilir.

        Örnek:
            ATGGCCTAA  → MA*  (Met-Ala-STOP)
        """
        protein = []
        for i in range(frame, len(dna) - 2, 3):
            codon = dna[i:i+3].upper()
            if len(codon) < 3:
                break
            aa = GENETIC_CODE.get(codon, 'X')
            protein.append(aa)
        return "".join(protein)

    # ──────────────────────────────────────────────────────────────────
    # ORF TESPİTİ
    # ──────────────────────────────────────────────────────────────────

    def find_orfs(
        self,
        dna_string: str,
        min_aa_length: int = 50,
        require_start: bool = True,
        both_strands: bool = True,
    ) -> List[dict]:
        """
        6 reading frame'de tüm ORF'leri bulur.

        Parametreler:
            min_aa_length : Minimum protein uzunluğu (aminoasit)
            require_start : True → ATG ile başlama zorunlu
            both_strands  : True → her iki zinciri de tara

        Returns: ORF sözlüklerinin listesi.
        """
        orfs: List[dict] = []
        sequences = [(dna_string, '+')]
        if both_strands:
            sequences.append((self.reverse_complement_str(dna_string), '-'))

        seq_len = len(dna_string)

        for sequence, strand in sequences:
            for frame in range(3):
                orfs.extend(self._find_orfs_in_frame(
                    sequence, frame, strand,
                    min_aa_length, require_start, seq_len
                ))

        return orfs

    def _find_orfs_in_frame(
        self,
        dna: str,
        frame: int,
        strand: str,
        min_aa_length: int,
        require_start: bool,
        seq_len: int,
    ) -> List[dict]:
        """Belirli bir frame'deki ORF'leri tarar."""
        orfs: List[dict] = []
        i = frame
        n = len(dna)
        in_orf = False
        orf_start = 0

        while i <= n - 3:
            codon = dna[i:i+3].upper()
            if len(codon) < 3:
                break

            if not in_orf:
                # Yeni ORF başlat
                if require_start:
                    if codon == START_CODON:
                        in_orf = True
                        orf_start = i
                else:
                    # ATG zorunlu değilse, stop sonrası her açılış ORF olabilir
                    if codon not in STOP_CODONS:
                        in_orf = True
                        orf_start = i
            else:
                if codon in STOP_CODONS:
                    # ORF bitti
                    orf_len = i - orf_start  # bp olarak
                    aa_len  = orf_len // 3
                    if aa_len >= min_aa_length:
                        orf_dna     = dna[orf_start:i+3]   # stop dahil
                        protein_seq = self.translate(orf_dna, 0)
                        # Stop karakterini at
                        if protein_seq.endswith('*'):
                            protein_seq = protein_seq[:-1]

                        # Strand bazında orijinal koordinata çevir
                        if strand == '+':
                            real_start = orf_start
                            real_end   = i + 3
                        else:
                            real_start = seq_len - (i + 3)
                            real_end   = seq_len - orf_start

                        orfs.append({
                            'start':       real_start,
                            'end':         real_end,
                            'frame':       frame + 1 if strand == '+' else -(frame + 1),
                            'strand':      strand,
                            'dna_seq':     orf_dna,
                            'protein_seq': protein_seq,
                            'aa_length':   len(protein_seq),
                        })
                    in_orf = False

            i += 3

        return orfs

    # ──────────────────────────────────────────────────────────────────
    # PROTEİN ÖZELLİKLERİ
    # ──────────────────────────────────────────────────────────────────

    def molecular_weight(self, protein_seq: str) -> float:
        """
        Protein molekül ağırlığı (Dalton).

        Hesap: Σ(AA kütleleri) + 1 su molekülü (peptid bağı sayısına bağlı)
        """
        if not protein_seq:
            return 0.0
        weight = sum(AA_WEIGHTS.get(aa, 0.0) for aa in protein_seq)
        weight += WATER_MASS
        return weight

    def gravy_score(self, protein_seq: str) -> float:
        """
        GRAVY (Grand Average of Hydropathy) skoru.

        Pozitif → hidrofobik (membran proteini olabilir)
        Negatif → hidrofilik (sitoplazmik / sekrete olan)
        """
        if not protein_seq:
            return 0.0
        scores = [HYDROPATHY.get(aa, 0.0) for aa in protein_seq if aa in HYDROPATHY]
        if not scores:
            return 0.0
        return sum(scores) / len(scores)

    def isoelectric_point(self, protein_seq: str) -> float:
        """
        İzoelektrik nokta (pI) — proteinin nötr yüklü olduğu pH değeri.
        Bisection method ile yaklaşık hesaplama (Henderson-Hasselbalch).
        """
        if not protein_seq:
            return 7.0

        def net_charge(pH: float) -> float:
            charge = 0.0
            # N-terminus (pozitif)
            charge += 1.0 / (1.0 + 10.0 ** (pH - PKA_N_TERM))
            # C-terminus (negatif)
            charge -= 1.0 / (1.0 + 10.0 ** (PKA_C_TERM - pH))

            for aa in protein_seq:
                if aa not in PKA_SIDE_CHAIN:
                    continue
                pka = PKA_SIDE_CHAIN[aa]
                if aa in POSITIVE_AA:
                    charge += 1.0 / (1.0 + 10.0 ** (pH - pka))
                elif aa in NEGATIVE_AA or aa in ('C', 'Y'):
                    charge -= 1.0 / (1.0 + 10.0 ** (pka - pH))
            return charge

        # Bisection
        pH_low, pH_high = 0.0, 14.0
        for _ in range(50):
            pH_mid = (pH_low + pH_high) / 2.0
            ch = net_charge(pH_mid)
            if abs(ch) < 0.001:
                return pH_mid
            if ch > 0:
                pH_low = pH_mid
            else:
                pH_high = pH_mid
        return (pH_low + pH_high) / 2.0

    def amino_acid_composition(self, protein_seq: str) -> Dict[str, int]:
        """Aminoasit sayımı."""
        if not protein_seq:
            return {}
        comp: Dict[str, int] = {}
        for aa in protein_seq:
            if aa == '*':
                continue
            comp[aa] = comp.get(aa, 0) + 1
        return comp

    def codon_usage(self, dna_seq: str, frame: int = 0) -> Dict[str, int]:
        """Kodon kullanım frekansları."""
        usage: Dict[str, int] = {}
        for i in range(frame, len(dna_seq) - 2, 3):
            codon = dna_seq[i:i+3].upper()
            if len(codon) == 3 and all(c in "ACGT" for c in codon):
                usage[codon] = usage.get(codon, 0) + 1
        return usage

    # ──────────────────────────────────────────────────────────────────
    # HEPSİ BİR ARADA
    # ──────────────────────────────────────────────────────────────────

    def analyze_protein(self, protein_seq: str) -> dict:
        """Bir proteinin tüm özelliklerini hesaplar."""
        # Stop karakteri varsa at
        clean_seq = protein_seq.replace('*', '')
        return {
            'length':         len(clean_seq),
            'mol_weight':     self.molecular_weight(clean_seq),
            'pI':             self.isoelectric_point(clean_seq),
            'gravy':          self.gravy_score(clean_seq),
            'aa_composition': self.amino_acid_composition(clean_seq),
        }
