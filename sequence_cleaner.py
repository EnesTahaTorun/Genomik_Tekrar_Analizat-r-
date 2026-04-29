"""
models/sequence_cleaner.py
FASTA formatındaki dosyaları okuyan, temizleyen ve NumPy array'e çeviren sınıf.
"""
import re
from typing import List, Tuple

import numpy as np

try:
    from Bio import SeqIO
    BIOPYTHON_AVAILABLE = True
except ImportError:
    BIOPYTHON_AVAILABLE = False


# Belirsiz nükleotit → en olası baz eşlemeleri (IUPAC kodu)
AMBIGUOUS_MAP = {
    'R': 'A', 'Y': 'C', 'S': 'G', 'W': 'A',
    'K': 'G', 'M': 'A', 'B': 'C', 'D': 'A',
    'H': 'A', 'V': 'A', 'N': 'A', 'U': 'T',
}


class SequenceCleaner:
    """
    FASTA dizilerini yükler ve standart olmayan karakterleri temizler.
    Bellek verimliliği için diziyi NumPy char array olarak saklar.
    """

    def __init__(self, replace_ambiguous: bool = True):
        """
        Parameters
        ----------
        replace_ambiguous : bool
            True → belirsiz karakterleri en olası baza çevir.
            False → tamamen sil.
        """
        self.replace_ambiguous = replace_ambiguous

    # ------------------------------------------------------------------
    # Genel okuma arayüzü
    # ------------------------------------------------------------------

    def read_fasta(self, filepath: str) -> List[Tuple[str, np.ndarray]]:
        """
        FASTA dosyasını okur ve liste döndürür:
        [(sequence_id, numpy_char_array), ...]
        """
        if BIOPYTHON_AVAILABLE:
            return self._read_with_biopython(filepath)
        else:
            return self._read_manual(filepath)

    # ------------------------------------------------------------------
    # BioPython ile okuma (birincil yöntem)
    # ------------------------------------------------------------------

    def _read_with_biopython(self, filepath: str) -> List[Tuple[str, np.ndarray]]:
        sequences: List[Tuple[str, np.ndarray]] = []
        for record in SeqIO.parse(filepath, "fasta"):
            raw = str(record.seq).upper()
            cleaned = self._clean_sequence(raw)
            arr = np.array(list(cleaned), dtype="U1")
            sequences.append((record.id, arr))
        return sequences

    # ------------------------------------------------------------------
    # Manuel okuma (BioPython yoksa yedek)
    # ------------------------------------------------------------------

    def _read_manual(self, filepath: str) -> List[Tuple[str, np.ndarray]]:
        sequences: List[Tuple[str, np.ndarray]] = []
        current_id: Optional[str] = None
        current_seq_parts: List[str] = []

        with open(filepath, "r") as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    if current_id is not None:
                        raw = "".join(current_seq_parts).upper()
                        cleaned = self._clean_sequence(raw)
                        arr = np.array(list(cleaned), dtype="U1")
                        sequences.append((current_id, arr))
                    current_id = line[1:].split()[0]
                    current_seq_parts = []
                else:
                    current_seq_parts.append(line)

            # Son dizi
            if current_id is not None:
                raw = "".join(current_seq_parts).upper()
                cleaned = self._clean_sequence(raw)
                arr = np.array(list(cleaned), dtype="U1")
                sequences.append((current_id, arr))

        return sequences

    # ------------------------------------------------------------------
    # Temizleme
    # ------------------------------------------------------------------

    def _clean_sequence(self, seq: str) -> str:
        """Belirsiz ve standart dışı karakterleri temizler / değiştirir."""
        if self.replace_ambiguous:
            for ambig, base in AMBIGUOUS_MAP.items():
                seq = seq.replace(ambig, base)
        # Kalan ACGT dışı her şeyi sil
        seq = re.sub(r"[^ACGT]", "", seq)
        return seq

    # ------------------------------------------------------------------
    # İstatistik
    # ------------------------------------------------------------------

    def get_stats(self, sequence: np.ndarray) -> dict:
        """Dizi hakkında temel istatistikler döndürür."""
        total = len(sequence)
        if total == 0:
            return {"length": 0, "gc_content": 0.0, "base_counts": {}}

        counts = {}
        for base in "ACGT":
            counts[base] = int(np.sum(sequence == base))
        gc = counts["G"] + counts["C"]
        gc_content = round(gc / total * 100, 2)

        return {
            "length":      total,
            "gc_content":  gc_content,
            "base_counts": counts,
        }
