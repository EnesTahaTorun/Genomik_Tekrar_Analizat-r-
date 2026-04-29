"""
repeat_objects.py
Her bir tekrarı bir nesne olarak tutan veri modelleri.
"""
from dataclasses import dataclass, field
from enum import Enum
from typing import Optional, Dict


class RepeatType(Enum):
    SSR           = "SSR"
    MINISATELLITE = "Minisatellite"
    LCR           = "LCR"
    INTERSPERSED  = "Interspersed"
    INVERTED      = "Inverted"
    PALINDROME    = "Palindrome"
    DISPERSED     = "Dispersed"
    SEGMENTAL     = "Segmental"
    ORF           = "ORF"


@dataclass
class RepeatRecord:
    repeat_type:    RepeatType
    start_pos:      int
    end_pos:        int
    sequence:       str
    unit:           Optional[str]   = None
    copies:         Optional[float] = None
    hamming_score:  Optional[float] = None
    entropy:        Optional[float] = None
    p_value:        Optional[float] = None
    z_score:        Optional[float] = None
    motif_name:     Optional[str]   = None
    motif_category: Optional[str]   = None
    arm_length:     Optional[int]   = None
    spacer_len:     Optional[int]   = None
    partner_start:  Optional[int]   = None
    partner_end:    Optional[int]   = None
    identity:       Optional[float] = None
    frame:          Optional[int]   = None
    strand:         Optional[str]   = None
    protein_seq:    Optional[str]   = None
    protein_length: Optional[int]   = None
    mol_weight:     Optional[float] = None
    pI:             Optional[float] = None
    gravy:          Optional[float] = None
    aa_composition: Optional[Dict[str, int]] = field(default=None)

    @property
    def length(self) -> int:
        return self.end_pos - self.start_pos

    def to_dict(self) -> dict:
        seq_display = (self.sequence[:60] + "...") if len(self.sequence) > 60 else self.sequence
        prot_display = (self.protein_seq[:50] + "...") if (self.protein_seq and len(self.protein_seq) > 50) else self.protein_seq
        return {
            "type":           self.repeat_type.value,
            "start":          self.start_pos,
            "end":            self.end_pos,
            "length":         self.length,
            "sequence":       seq_display,
            "unit":           self.unit,
            "copies":         round(self.copies, 2) if self.copies is not None else None,
            "entropy":        round(self.entropy, 4) if self.entropy is not None else None,
            "p_value":        f"{self.p_value:.2e}" if self.p_value is not None else None,
            "z_score":        round(self.z_score, 3) if self.z_score is not None else None,
            "motif_name":     self.motif_name,
            "motif_category": self.motif_category,
            "arm_length":     self.arm_length,
            "spacer_len":     self.spacer_len,
            "partner_start":  self.partner_start,
            "partner_end":    self.partner_end,
            "identity":       round(self.identity, 2) if self.identity is not None else None,
            "frame":          self.frame,
            "strand":         self.strand,
            "protein_seq":    prot_display,
            "protein_length": self.protein_length,
            "mol_weight":     round(self.mol_weight, 2) if self.mol_weight is not None else None,
            "pI":             round(self.pI, 2) if self.pI is not None else None,
            "gravy":          round(self.gravy, 3) if self.gravy is not None else None,
        }

    def __repr__(self):
        return (f"RepeatRecord({self.repeat_type.value}, "
                f"{self.start_pos}–{self.end_pos}, len={self.length})")
