"""
gui_main.py
CustomTkinter ile modern genomik analiz arayüzü.
Adım 8: Tam paket yardım sistemi
  • Tooltip ipuçları (parametre yanlarındaki ⓘ)
  • Yardım sekmesi (kapsamlı rehber)
  • Akıllı sonuç yorumcusu (her grafiğin altında)
"""
from __future__ import annotations

import os
import threading
import tkinter as tk
import tkinter.ttk as ttk
from tkinter import filedialog, messagebox
from typing import Dict, List, Optional

import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.patches import Patch, Rectangle

import customtkinter as ctk
import numpy as np

from main_controller import MainController
from repeat_objects import RepeatRecord, RepeatType
from protein_analyzer import AA_NAMES
from help_database import (
    TOOLTIPS, TOPICS,
    interpret_track_view, interpret_entropy,
    interpret_pie_chart, interpret_protein_stats,
    interpret_category_chart,
)


# ══════════════════════════════════════════════════════════════════════════
# TOOLTIP WIDGET — ⓘ ikonlu anında ipuçları
# ══════════════════════════════════════════════════════════════════════════

class Tooltip:
    """Bir widget'ın üzerine fareyle gelince açıklama balonu gösterir."""

    def __init__(self, widget, text: str, delay: int = 400):
        self.widget = widget
        self.text   = text
        self.delay  = delay
        self.tooltip: Optional[tk.Toplevel] = None
        self._after_id = None

        widget.bind("<Enter>", self._on_enter)
        widget.bind("<Leave>", self._on_leave)
        widget.bind("<Button-1>", self._on_leave)

    def _on_enter(self, _):
        self._after_id = self.widget.after(self.delay, self._show)

    def _on_leave(self, _):
        if self._after_id:
            self.widget.after_cancel(self._after_id)
            self._after_id = None
        self._hide()

    def _show(self):
        if self.tooltip:
            return
        x = self.widget.winfo_rootx() + 25
        y = self.widget.winfo_rooty() + 25

        self.tooltip = tk.Toplevel(self.widget)
        self.tooltip.wm_overrideredirect(True)
        self.tooltip.wm_geometry(f"+{x}+{y}")
        self.tooltip.attributes("-topmost", True)

        # İçerik
        frame = tk.Frame(self.tooltip, background="#1F2937",
                         relief="solid", borderwidth=1)
        frame.pack()
        label = tk.Label(
            frame, text=self.text,
            background="#1F2937", foreground="#E6EDF3",
            font=("Segoe UI", 9), justify="left",
            wraplength=320, padx=10, pady=8,
        )
        label.pack()

    def _hide(self):
        if self.tooltip:
            self.tooltip.destroy()
            self.tooltip = None


def make_info_icon(parent, tooltip_key: str, color: str = "#58A6FF"):
    """Bir parametrenin yanına eklenecek ⓘ ikonu üretir."""
    text = TOOLTIPS.get(tooltip_key, "Bilgi yok")
    label = ctk.CTkLabel(
        parent, text="ⓘ",
        font=ctk.CTkFont(size=12, weight="bold"),
        text_color=color, width=18, height=18,
        cursor="hand2",
    )
    Tooltip(label, text)
    return label

# ── Renkler ─────────────────────────────────────────────────────────────────
REPEAT_COLORS = {
    RepeatType.SSR:           "#E74C3C",
    RepeatType.MINISATELLITE: "#F39C12",
    RepeatType.LCR:           "#9B59B6",
    RepeatType.INTERSPERSED:  "#3498DB",
    RepeatType.INVERTED:      "#2ECC71",
    RepeatType.PALINDROME:    "#F1C40F",
    RepeatType.DISPERSED:     "#E67E22",
    RepeatType.SEGMENTAL:     "#FF6B9D",
    RepeatType.ORF:           "#00D9FF",   # Cyan
}

CATEGORY_COLORS = {
    "SINE": "#3498DB", "LINE": "#2980B9", "LTR": "#1ABC9C",
    "DNA_TE": "#16A085", "Satellite": "#E74C3C",
    "Telomere": "#C0392B", "Centromere": "#9B59B6",
    "rRNA": "#F39C12", "tRNA": "#E67E22", "Promoter": "#F1C40F",
    "CRISPR": "#FF6B9D", "Disease": "#FF4757", "Mobile": "#A569BD",
    "Origin": "#48C9B0", "Special": "#5DADE2", "Endonuclease": "#F8B739",
    "Other": "#95A5A6",
}

# Aminoasit sınıf renkleri (kimyasal özelliklerine göre)
AA_GROUP_COLORS = {
    'A': "#A6CEE3", 'V': "#A6CEE3", 'L': "#A6CEE3",
    'I': "#A6CEE3", 'M': "#A6CEE3",            # Hidrofobik (mavi)
    'F': "#1F78B4", 'W': "#1F78B4", 'Y': "#1F78B4",  # Aromatik (koyu mavi)
    'S': "#B2DF8A", 'T': "#B2DF8A", 'N': "#B2DF8A",
    'Q': "#B2DF8A",                              # Polar (yeşil)
    'C': "#33A02C", 'G': "#33A02C", 'P': "#33A02C",  # Özel (koyu yeşil)
    'D': "#FB9A99", 'E': "#FB9A99",             # Negatif (pembe)
    'K': "#E31A1C", 'R': "#E31A1C", 'H': "#E31A1C",  # Pozitif (kırmızı)
}

DARK_BG  = "#0D1117"
PANEL_BG = "#161B22"
CARD_BG  = "#21262D"
BORDER   = "#30363D"
TEXT_PRI = "#E6EDF3"
TEXT_SEC = "#8B949E"
ACCENT   = "#238636"

ctk.set_appearance_mode("dark")
ctk.set_default_color_theme("blue")


class GenomicAnalyzerApp(ctk.CTk):

    def __init__(self):
        super().__init__()
        self.title("🧬  Genomik Tekrar Analizörü  •  Yardım Sistemi Aktif")
        self.geometry("1500x980")
        self.minsize(1200, 820)
        self.configure(fg_color=DARK_BG)

        self.controller  = MainController(progress_callback=self._cb_progress)
        self.fasta_path: Optional[str] = None
        self.motif_path: Optional[str] = None
        self._all_rows:  List[tuple]   = []
        self._rc_var     = ctk.StringVar(value="")
        self._category_vars: dict      = {}
        self._selected_orf_index: Optional[int] = None

        # Çoklu karşılaştırma state
        self._comparison_datasets: List[Dict] = []  # [{name, path, controller, ...}]

        self._build_layout()
        self._configure_treeview_style()

    def _build_layout(self):
        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)
        self._build_sidebar()
        self._build_content()

    # ========================================================================
    # KENAR ÇUBUĞU
    # ========================================================================

    def _build_sidebar(self):
        sb_outer = ctk.CTkFrame(self, width=325, corner_radius=0, fg_color=PANEL_BG)
        sb_outer.grid(row=0, column=0, sticky="nsew")
        sb_outer.grid_propagate(False)
        sb_outer.grid_rowconfigure(0, weight=1)
        sb_outer.grid_columnconfigure(0, weight=1)
        
        sb = ctk.CTkScrollableFrame(sb_outer, fg_color=PANEL_BG,
                                     scrollbar_button_color=BORDER,
                                     corner_radius=0)
        sb.grid(row=0, column=0, sticky="nsew")
        sb.grid_columnconfigure(0, weight=1)
        row = 0
        logo = ctk.CTkFrame(sb, fg_color="transparent")
        logo.grid(row=row, column=0, padx=16, pady=(10, 4), sticky="ew"); row += 1
        ctk.CTkLabel(logo, text="🧬", font=("Arial", 36)).pack()
        ctk.CTkLabel(logo, text="Genomik Tekrar Analizörü",
                     font=ctk.CTkFont(size=15, weight="bold"),
                     text_color=TEXT_PRI).pack(pady=(2, 0))
        ctk.CTkLabel(logo, text="ORF • Protein • Aminoasit Analizi",
                     font=ctk.CTkFont(size=9), text_color=TEXT_SEC).pack()

        self._divider(sb, row); row += 1
        self._sec_label(sb, "📂  Dosya Yükleme", row); row += 1

        self.lbl_fasta = self._file_block(
            sb, row, btn_text="FASTA Dosyası Yükle",
            btn_cmd=self._load_fasta, default_text="Henüz seçilmedi"); row += 1
        self.lbl_motif = self._file_block(
            sb, row, btn_text="Motif Listesi Yükle",
            btn_cmd=self._load_motifs,
            default_text="motifs.json (160+ motif)", color="#2C3E50"); row += 1

        self._divider(sb, row); row += 1
        self._sec_label(sb, "⚙️  Analiz Parametreleri", row); row += 1

        pf = ctk.CTkScrollableFrame(sb, height=400, fg_color="transparent",
                                    scrollbar_button_color=BORDER)
        pf.grid(row=row, column=0, padx=8, pady=4, sticky="ew"); row += 1
        pf.grid_columnconfigure(1, weight=1)
        self._build_params(pf)

        self.btn_run = ctk.CTkButton(
            sb, text="▶   ANALİZİ BAŞLAT",
            command=self._run_analysis, height=44,
            font=ctk.CTkFont(size=13, weight="bold"),
            fg_color="#238636", hover_color="#2EA043", corner_radius=8)
        self.btn_run.grid(row=row, column=0, padx=10, pady=(8, 3), sticky="ew"); row += 1

        # PDF Rapor butonu - öne çıkan kırmızı
        self.btn_export_pdf = ctk.CTkButton(
            sb, text="📄  PDF RAPOR OLUŞTUR",
            command=self._export_pdf, height=38,
            font=ctk.CTkFont(size=12, weight="bold"),
            fg_color="#C44536", hover_color="#A03828",
            corner_radius=8, state="disabled")
        self.btn_export_pdf.grid(row=row, column=0, padx=10, pady=2, sticky="ew"); row += 1

        # CSV ve Protein FASTA butonları yan yana
        export_frame = ctk.CTkFrame(sb, fg_color="transparent")
        export_frame.grid(row=row, column=0, padx=10, pady=2, sticky="ew"); row += 1
        export_frame.grid_columnconfigure(0, weight=1)
        export_frame.grid_columnconfigure(1, weight=1)

        self.btn_export = ctk.CTkButton(
            export_frame, text="💾  CSV", command=self._export_results, height=30,
            fg_color=CARD_BG, hover_color=BORDER,
            border_color=BORDER, border_width=1, state="disabled")
        self.btn_export.grid(row=0, column=0, padx=(0, 2), sticky="ew")

        self.btn_export_prot = ctk.CTkButton(
            export_frame, text="🧪  Protein FASTA",
            command=self._export_proteins, height=30,
            fg_color=CARD_BG, hover_color=BORDER,
            border_color=BORDER, border_width=1, state="disabled")
        self.btn_export_prot.grid(row=0, column=1, padx=(2, 0), sticky="ew")

        self.pb = ctk.CTkProgressBar(sb, height=6, corner_radius=3,
                                     progress_color=ACCENT)
        self.pb.grid(row=row, column=0, padx=12, pady=(8, 2), sticky="ew"); row += 1
        self.pb.set(0)

        self.lbl_progress = ctk.CTkLabel(
            sb, text="Hazır", font=ctk.CTkFont(size=10),
            text_color=TEXT_SEC, anchor="w")
        self.lbl_progress.grid(row=row, column=0, padx=14, pady=(0, 4), sticky="ew"); row += 1

        self._divider(sb, row); row += 1
        self._build_legend(sb, row); row += 1

    def _divider(self, parent, row):
        ctk.CTkFrame(parent, height=1, fg_color=BORDER).grid(
            row=row, column=0, sticky="ew", padx=8, pady=4)

    def _sec_label(self, parent, text, row):
        ctk.CTkLabel(parent, text=text,
                     font=ctk.CTkFont(size=12, weight="bold"),
                     text_color=TEXT_SEC, anchor="w"
                     ).grid(row=row, column=0, padx=14, pady=(8, 2), sticky="ew")

    def _file_block(self, parent, row, btn_text, btn_cmd,
                    default_text, color="#1F6FEB"):
        frame = ctk.CTkFrame(parent, fg_color="transparent")
        frame.grid(row=row, column=0, padx=10, pady=3, sticky="ew")
        frame.grid_columnconfigure(0, weight=1)
        lbl = ctk.CTkLabel(frame, text=default_text,
                           font=ctk.CTkFont(size=10), text_color=TEXT_SEC,
                           anchor="w", wraplength=275)
        lbl.grid(row=0, column=0, sticky="ew")
        ctk.CTkButton(frame, text=btn_text, command=btn_cmd, height=32,
                      fg_color=color, hover_color="#1A4F8A",
                      font=ctk.CTkFont(size=11), corner_radius=6
                      ).grid(row=1, column=0, sticky="ew", pady=(3, 0))
        return lbl

    def _build_params(self, pf):
        def section(text, row, tip_key=None):
            frame = ctk.CTkFrame(pf, fg_color="transparent")
            frame.grid(row=row, column=0, columnspan=3, sticky="w",
                       padx=2, pady=(8, 2))
            ctk.CTkLabel(frame, text=text,
                         font=ctk.CTkFont(size=11, weight="bold"),
                         text_color="#58A6FF", anchor="w").pack(side="left")
            if tip_key:
                make_info_icon(frame, tip_key).pack(side="left", padx=(4, 0))

        def check(parent, text, var, row, tip_key=None):
            frame = ctk.CTkFrame(parent, fg_color="transparent")
            frame.grid(row=row, column=0, columnspan=3, sticky="w", pady=2)
            ctk.CTkCheckBox(frame, text=text, variable=var,
                            font=ctk.CTkFont(size=11), height=26
                            ).pack(side="left")
            if tip_key:
                make_info_icon(frame, tip_key).pack(side="left", padx=(4, 0))

        def entry(parent, label, attr, default, row, tip_key=None):
            ctk.CTkLabel(parent, text=label, font=ctk.CTkFont(size=10),
                         anchor="w", text_color=TEXT_SEC
                         ).grid(row=row, column=0, sticky="w", pady=2, padx=2)
            e = ctk.CTkEntry(parent, width=60, height=26,
                             font=ctk.CTkFont(size=11))
            e.insert(0, default)
            e.grid(row=row, column=1, sticky="e", pady=2, padx=2)
            setattr(self, attr, e)
            if tip_key:
                icon = make_info_icon(parent, tip_key, color=TEXT_SEC)
                icon.grid(row=row, column=2, sticky="w", padx=(2, 4))

        r = 0
        self.var_ssr = ctk.BooleanVar(value=True)
        section("🔴  SSR / Mikrosatellit", r, "ssr_main"); r += 1
        check(pf, "SSR Ara", self.var_ssr, r); r += 1
        entry(pf, "Min birim:", "e_ssr_min", "1", r, "ssr_min_unit"); r += 1
        entry(pf, "Max birim:", "e_ssr_max", "3", r, "ssr_max_unit"); r += 1
        entry(pf, "Min kopya:", "e_ssr_copy", "3", r, "ssr_min_copies"); r += 1

        self.var_mini = ctk.BooleanVar(value=True)
        section("🟠  Minisatellit", r, "mini_main"); r += 1
        check(pf, "Minisatellit Ara", self.var_mini, r); r += 1
        entry(pf, "Min birim:", "e_min_min", "10", r); r += 1
        entry(pf, "Max birim:", "e_min_max", "20", r); r += 1

        self.var_lcr = ctk.BooleanVar(value=True)
        section("🟣  LCR", r, "lcr_main"); r += 1
        check(pf, "LCR Ara", self.var_lcr, r); r += 1
        entry(pf, "Pencere:",       "e_lcr_win", "50",  r, "lcr_window"); r += 1
        entry(pf, "Entropi H<:", "e_entropy", "1.5", r, "lcr_entropy"); r += 1

        self.var_inv = ctk.BooleanVar(value=True)
        section("🟢  Inverted Repeat", r, "inv_main"); r += 1
        check(pf, "Inverted Ara", self.var_inv, r); r += 1
        entry(pf, "Min kol:",    "e_inv_min", "6",  r, "inv_arm"); r += 1
        entry(pf, "Max kol:",    "e_inv_max", "30", r, "inv_arm"); r += 1
        entry(pf, "Max spacer:", "e_inv_spc", "15", r, "inv_spacer"); r += 1

        self.var_pal = ctk.BooleanVar(value=True)
        self.var_re  = ctk.BooleanVar(value=True)
        section("🟡  Palindrom", r, "pal_main"); r += 1
        check(pf, "Palindrom Ara",  self.var_pal, r); r += 1
        check(pf, "RE Bölgeleri",   self.var_re,  r, "pal_re"); r += 1
        entry(pf, "Min uzunluk:", "e_pal_min", "4",  r); r += 1
        entry(pf, "Max uzunluk:", "e_pal_max", "20", r); r += 1
        entry(pf, "Max spacer:",  "e_pal_spc", "8",  r); r += 1

        self.var_disp = ctk.BooleanVar(value=True)
        section("🟤  Dispersed Repeat", r, "disp_main"); r += 1
        check(pf, "Dispersed Ara", self.var_disp, r); r += 1
        entry(pf, "K-mer:",      "e_disp_kmer",  "12",  r, "disp_kmer"); r += 1
        entry(pf, "Min kimlik:", "e_disp_ident", "80",  r, "disp_identity"); r += 1
        entry(pf, "Min uzunluk:","e_disp_len",   "50",  r); r += 1
        entry(pf, "Min mesafe:", "e_disp_dist",  "500", r, "disp_distance"); r += 1

        self.var_seg = ctk.BooleanVar(value=True)
        section("🩷  Segmental Duplikasyon", r, "seg_main"); r += 1
        check(pf, "Segmental Ara", self.var_seg, r); r += 1
        entry(pf, "K-mer:",      "e_seg_kmer",  "20",    r); r += 1
        entry(pf, "Min kimlik:", "e_seg_ident", "90",    r); r += 1
        entry(pf, "Min uzunluk:","e_seg_len",   "1000",  r); r += 1
        entry(pf, "Min mesafe:", "e_seg_dist",  "10000", r); r += 1

        self.var_inter = ctk.BooleanVar(value=True)
        section("🔵  Interspersed / Transpozon", r, "transposon"); r += 1
        check(pf, "Transpozon Ara", self.var_inter, r); r += 1

        self.var_orf      = ctk.BooleanVar(value=True)
        self.var_orf_atg  = ctk.BooleanVar(value=True)
        self.var_orf_both = ctk.BooleanVar(value=True)
        section("🩵  ORF / Protein", r, "orf_main"); r += 1
        check(pf, "ORF Tespit Et",      self.var_orf,      r); r += 1
        check(pf, "ATG ile başlasın",   self.var_orf_atg,  r, "orf_atg"); r += 1
        check(pf, "Her iki zincir (±)", self.var_orf_both, r, "orf_both"); r += 1
        entry(pf, "Min protein (AA):", "e_orf_min", "50", r, "orf_min_aa"); r += 1

        section("📐  Genel", r); r += 1
        entry(pf, "Uyumsuzluk %:", "e_mismatch", "10",   r, "mismatch"); r += 1
        entry(pf, "P-değer:",      "e_pthresh",  "0.05", r, "p_value"); r += 1

    def _build_legend(self, parent, row):
        lf = ctk.CTkFrame(parent, fg_color="transparent")
        lf.grid(row=row, column=0, padx=12, pady=4, sticky="ew")
        ctk.CTkLabel(lf, text="Tekrar Türleri",
                     font=ctk.CTkFont(size=11, weight="bold"),
                     text_color=TEXT_SEC).pack(anchor="w")
        entries = [
            ("SSR", "#E74C3C"), ("Minisatellit", "#F39C12"),
            ("LCR", "#9B59B6"), ("Interspersed", "#3498DB"),
            ("Inverted", "#2ECC71"), ("Palindrome", "#F1C40F"),
            ("Dispersed", "#E67E22"), ("Segmental", "#FF6B9D"),
            ("ORF / Protein", "#00D9FF"),
        ]
        for label, color in entries:
            row_f = ctk.CTkFrame(lf, fg_color="transparent")
            row_f.pack(anchor="w", fill="x", pady=1)
            c = tk.Canvas(row_f, width=14, height=14,
                          bg=PANEL_BG, highlightthickness=0)
            c.pack(side="left", padx=(0, 6))
            c.create_rectangle(1, 1, 13, 13, fill=color, outline="")
            ctk.CTkLabel(row_f, text=label, font=ctk.CTkFont(size=10),
                         text_color=TEXT_SEC).pack(side="left")

    # ========================================================================
    # ANA İÇERİK
    # ========================================================================

    def _build_content(self):
        content = ctk.CTkFrame(self, fg_color="transparent")
        content.grid(row=0, column=1, sticky="nsew", padx=(6, 10), pady=10)
        content.grid_rowconfigure(1, weight=1)
        content.grid_columnconfigure(0, weight=1)

        self._build_stats_bar(content)

        self.tabs = ctk.CTkTabview(content, fg_color=PANEL_BG,
                                   segmented_button_fg_color=CARD_BG,
                                   segmented_button_selected_color="#1F6FEB")
        self.tabs.grid(row=1, column=0, sticky="nsew")

        t1 = self.tabs.add("📋  Sonuçlar")
        t2 = self.tabs.add("🗺️  Track View")
        t3 = self.tabs.add("📈  Entropi")
        t4 = self.tabs.add("🥧  Tür Dağılımı")
        t5 = self.tabs.add("🧬  Motif Kategorileri")
        t6 = self.tabs.add("🩵  Protein Analizi")
        t7 = self.tabs.add("🌐  Çoklu Karşılaştırma")
        t8 = self.tabs.add("❓  Yardım & Rehber")
        for t in [t1, t2, t3, t4, t5, t6, t7, t8]:
            t.grid_rowconfigure(0, weight=1)
            t.grid_columnconfigure(0, weight=1)
        self._build_table(t1)
        self._build_track_tab(t2)
        self._build_entropy_tab(t3)
        self._build_pie_tab(t4)
        self._build_motif_tab(t5)
        self._build_protein_tab(t6)
        self._build_comparison_tab(t7)
        self._build_help_tab(t8)

    def _build_stats_bar(self, parent):
        bar = ctk.CTkFrame(parent, height=84, fg_color=PANEL_BG, corner_radius=8)
        bar.grid(row=0, column=0, sticky="ew", pady=(0, 8))
        bar.grid_propagate(False)

        self._stat_widgets = {}
        cards = [
            ("seq_len",       "Dizi Uzunluğu", "—", "#3498DB", "stat_seq_len"),
            ("gc_content",    "GC İçeriği",    "—", "#2ECC71", "stat_gc"),
            ("total_repeats", "Toplam",        "—", "#E74C3C", None),
            ("orf_count",     "ORF/Protein",   "—", "#00D9FF", "stat_orf"),
            ("inter_count",   "Motif",         "—", "#3498DB", "transposon"),
            ("disp_count",    "Dispersed",     "—", "#E67E22", "disp_main"),
            ("avg_pi",        "Ort. pI",       "—", "#9B59B6", "stat_pi"),
            ("coverage",      "Kapsam (%)",    "—", "#F39C12", "stat_coverage"),
        ]
        for key, label, default, color, tip_key in cards:
            card = ctk.CTkFrame(bar, fg_color=CARD_BG, corner_radius=6,
                                border_color=color, border_width=1)
            card.pack(side="left", padx=4, pady=8, fill="both", expand=True)
            ctk.CTkLabel(card, text=label, font=ctk.CTkFont(size=9),
                         text_color=TEXT_SEC).pack(pady=(5, 0))
            val = ctk.CTkLabel(card, text=default,
                               font=ctk.CTkFont(size=15, weight="bold"),
                               text_color=color)
            val.pack(pady=(1, 5))
            self._stat_widgets[key] = val
            # Tooltip ekle (kart üzerine fareyle gelince)
            if tip_key:
                Tooltip(card, TOOLTIPS.get(tip_key, ""))

    def _build_table(self, parent):
        top = ctk.CTkFrame(parent, fg_color="transparent")
        top.grid(row=0, column=0, sticky="nsew")
        top.grid_rowconfigure(2, weight=1)
        top.grid_columnconfigure(0, weight=1)

        # ═══════ ÖZET KARTLAR ═══════
        summary_frame = ctk.CTkFrame(top, fg_color=PANEL_BG, corner_radius=8)
        summary_frame.grid(row=0, column=0, sticky="ew", pady=(4, 4))

        ctk.CTkLabel(
            summary_frame,
            text="📊  Tekrar Türü Dağılımı",
            font=ctk.CTkFont(size=11, weight="bold"),
            text_color=TEXT_PRI,
        ).pack(anchor="w", padx=10, pady=(6, 2))

        cards_row = ctk.CTkFrame(summary_frame, fg_color="transparent")
        cards_row.pack(fill="x", padx=8, pady=(0, 8))

        # 9 tekrar türünün renk + ikon + label tanımı
        self._summary_cards = {}
        type_definitions = [
            ("SSR",           "🔴", "SSR",       "#E74C3C"),
            ("Minisatellite", "🟠", "Mini",       "#F39C12"),
            ("LCR",           "🟣", "LCR",        "#9B59B6"),
            ("Interspersed",  "🔵", "Motif",      "#3498DB"),
            ("Inverted",      "🟢", "Inverted",   "#2ECC71"),
            ("Palindrome",    "🟡", "Palindrom",  "#F1C40F"),
            ("Dispersed",     "🟤", "Dispersed",  "#E67E22"),
            ("Segmental",     "🩷", "Segmental",  "#FF6B9D"),
            ("ORF",           "🩵", "ORF",        "#00D9FF"),
        ]

        for key, icon, label, color in type_definitions:
            card = ctk.CTkFrame(cards_row, fg_color=CARD_BG,
                                border_color=color, border_width=2,
                                corner_radius=8)
            card.pack(side="left", padx=3, pady=2, fill="both", expand=True)

            # İkon + label (üst satır)
            ctk.CTkLabel(
                card, text=f"{icon}  {label}",
                font=ctk.CTkFont(size=10, weight="bold"),
                text_color=TEXT_SEC,
            ).pack(pady=(6, 0))

            # Sayı (büyük, renkli)
            count_label = ctk.CTkLabel(
                card, text="0",
                font=ctk.CTkFont(size=22, weight="bold"),
                text_color=color,
            )
            count_label.pack(pady=(0, 6))
            self._summary_cards[key] = count_label

            # Tooltip — tıklanabilir kart hissi
            Tooltip(card, f"{label} sayısı\n\nFiltrelemek için sol üstteki\nfiltre menüsünü kullanın.")

        # ═══════ FİLTRE BARI ═══════
        fb = ctk.CTkFrame(top, fg_color="transparent")
        fb.grid(row=1, column=0, sticky="ew", pady=6)

        ctk.CTkLabel(fb, text="Filtre:", text_color=TEXT_SEC).pack(side="left", padx=8)
        self.filter_var = ctk.StringVar(value="Tümü")
        ctk.CTkOptionMenu(
            fb, width=185, height=30,
            values=["Tümü", "SSR", "Minisatellite", "LCR",
                    "Interspersed", "Inverted", "Palindrome",
                    "Dispersed", "Segmental", "ORF"],
            variable=self.filter_var,
            command=lambda _: self._apply_filter()
        ).pack(side="left", padx=4)

        ctk.CTkLabel(fb, text="Ara:", text_color=TEXT_SEC).pack(side="left", padx=8)
        self.search_var = ctk.StringVar()
        self.search_var.trace("w", lambda *_: self._apply_filter())
        ctk.CTkEntry(fb, textvariable=self.search_var, width=200, height=30
                     ).pack(side="left", padx=4)

        ctk.CTkLabel(fb, textvariable=self._rc_var, text_color=TEXT_SEC,
                     font=ctk.CTkFont(size=10)).pack(side="right", padx=12)

        tf = ctk.CTkFrame(top, fg_color=PANEL_BG)
        tf.grid(row=2, column=0, sticky="nsew")
        tf.grid_rowconfigure(0, weight=1)
        tf.grid_columnconfigure(0, weight=1)

        cols = ("Tür", "Başlangıç", "Bitiş", "Uzunluk",
                "Frame", "Strand", "Protein (AA)", "MW (Da)", "pI", "Motif/Etiket")
        self.tree = ttk.Treeview(tf, columns=cols, show="headings",
                                 style="Dark.Treeview")
        widths = [110, 90, 90, 80, 60, 60, 90, 90, 60, 130]
        for col, w in zip(cols, widths):
            self.tree.heading(col, text=col,
                              command=lambda c=col: self._sort_tree(c))
            self.tree.column(col, width=w, anchor="center", minwidth=55)

        sy = ttk.Scrollbar(tf, orient="vertical",   command=self.tree.yview)
        sx = ttk.Scrollbar(tf, orient="horizontal", command=self.tree.xview)
        self.tree.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        self.tree.grid(row=0, column=0, sticky="nsew")
        sy.grid(row=0, column=1, sticky="ns")
        sx.grid(row=1, column=0, sticky="ew")

        self.tree.tag_configure("SSR",           foreground="#E74C3C")
        self.tree.tag_configure("Minisatellite", foreground="#F39C12")
        self.tree.tag_configure("LCR",           foreground="#9B59B6")
        self.tree.tag_configure("Interspersed",  foreground="#3498DB")
        self.tree.tag_configure("Inverted",      foreground="#2ECC71")
        self.tree.tag_configure("Palindrome",    foreground="#F1C40F")
        self.tree.tag_configure("Dispersed",     foreground="#E67E22")
        self.tree.tag_configure("Segmental",     foreground="#FF6B9D")
        self.tree.tag_configure("ORF",           foreground="#00D9FF")
        self.tree.tag_configure("even",          background="#1A1F28")

    def _build_track_tab(self, parent):
        self._track_fig, self._track_ax = self._make_fig_with_interpreter(
            parent, "track_canvas", "track_interp_label",
            "🔍 Bu Track'i Yorumla", self._show_track_interpretation)

    def _build_entropy_tab(self, parent):
        self._ent_fig, self._ent_ax = self._make_fig_with_interpreter(
            parent, "ent_canvas", "ent_interp_label",
            "🔍 Entropi Grafiğini Yorumla", self._show_entropy_interpretation)

    def _build_pie_tab(self, parent):
        self._pie_fig, self._pie_ax = self._make_fig_with_interpreter(
            parent, "pie_canvas", "pie_interp_label",
            "🔍 Bu Dağılımı Yorumla", self._show_pie_interpretation)

    def _build_motif_tab(self, parent):
        left = ctk.CTkFrame(parent, fg_color=PANEL_BG, corner_radius=8, width=350)
        left.grid(row=0, column=0, sticky="nsew", padx=(8, 4), pady=8)
        left.grid_propagate(False)
        ctk.CTkLabel(left, text="🔧  Motif Kategorisi Filtresi",
                     font=ctk.CTkFont(size=14, weight="bold"),
                     text_color=TEXT_PRI).pack(anchor="w", padx=14, pady=(12, 4))
        ctk.CTkLabel(left, text="Sadece seçili kategoriler aranır.",
                     font=ctk.CTkFont(size=10), text_color=TEXT_SEC,
                     justify="left", wraplength=320
                     ).pack(anchor="w", padx=14, pady=(0, 8))

        btn_frame = ctk.CTkFrame(left, fg_color="transparent")
        btn_frame.pack(fill="x", padx=14, pady=4)
        ctk.CTkButton(btn_frame, text="Tümünü Seç", height=28,
                      fg_color=ACCENT, command=self._select_all_categories
                      ).pack(side="left", padx=2, fill="x", expand=True)
        ctk.CTkButton(btn_frame, text="Tümünü Kaldır", height=28,
                      fg_color=CARD_BG, border_color=BORDER, border_width=1,
                      command=self._deselect_all_categories
                      ).pack(side="left", padx=2, fill="x", expand=True)

        self._cat_scroll = ctk.CTkScrollableFrame(
            left, fg_color="transparent", scrollbar_button_color=BORDER)
        self._cat_scroll.pack(fill="both", expand=True, padx=10, pady=8)

        self._cat_status_label = ctk.CTkLabel(
            left, text="📂 Henüz motif yüklenmedi",
            font=ctk.CTkFont(size=10), text_color=TEXT_SEC)
        self._cat_status_label.pack(pady=(0, 10))

        right = ctk.CTkFrame(parent, fg_color=DARK_BG)
        right.grid(row=0, column=1, sticky="nsew", padx=(4, 8), pady=8)
        right.grid_rowconfigure(0, weight=1)
        right.grid_columnconfigure(0, weight=1)
        fig, ax = plt.subplots(figsize=(8, 5))
        fig.patch.set_facecolor(DARK_BG)
        ax.set_facecolor(PANEL_BG)
        canvas = FigureCanvasTkAgg(fig, master=right)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        self._cat_fig = fig
        self._cat_ax  = ax
        self._cat_canvas = canvas
        self._empty_ax(ax, canvas, "Motif kategori dağılımı buraya gelecek")

        # Yorumcu paneli
        cat_interp_frame = ctk.CTkFrame(right, fg_color=PANEL_BG,
                                         corner_radius=8, height=130)
        cat_interp_frame.grid(row=1, column=0, sticky="ew", pady=(6, 0))
        cat_interp_frame.grid_propagate(False)
        cat_interp_frame.grid_columnconfigure(0, weight=1)

        ctk.CTkButton(
            cat_interp_frame, text="🔍 Bu Dağılımı Yorumla",
            command=self._show_category_interpretation, height=32,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color="#1F6FEB", hover_color="#1A4F8A",
            corner_radius=6,
        ).grid(row=0, column=0, padx=10, pady=(8, 4), sticky="w")

        self._cat_interp_text = ctk.CTkTextbox(
            cat_interp_frame, height=80, fg_color=CARD_BG,
            font=("Segoe UI", 10), text_color=TEXT_PRI,
            wrap="word", border_color=BORDER, border_width=1,
        )
        self._cat_interp_text.grid(row=1, column=0, padx=10,
                                    pady=(0, 8), sticky="ew")
        self._cat_interp_text.insert(
            "1.0",
            "💡 Analiz tamamlandıktan sonra butona basın — "
            "motif kategorinizin biyolojik anlamını öğrenin."
        )
        self._cat_interp_text.configure(state="disabled")

        parent.grid_columnconfigure(1, weight=1)

    # ── ADIM 6: PROTEİN ANALİZİ SEKMESİ ─────────────────────────────────────

    def _build_protein_tab(self, parent):
        """Sol: ORF listesi   Sağ üst: Protein dizisi   Sağ alt: AA komp + Codon usage"""
        # Sol: ORF seçim listesi
        left = ctk.CTkFrame(parent, fg_color=PANEL_BG, corner_radius=8, width=320)
        left.grid(row=0, column=0, sticky="nsew", padx=(8, 4), pady=8)
        left.grid_propagate(False)
        left.grid_rowconfigure(2, weight=1)

        ctk.CTkLabel(left, text="🧬  Bulunan ORF'ler",
                     font=ctk.CTkFont(size=14, weight="bold"),
                     text_color=TEXT_PRI).grid(row=0, column=0, sticky="w",
                                              padx=14, pady=(12, 2))
        self._orf_count_label = ctk.CTkLabel(
            left, text="(analiz bekleniyor)",
            font=ctk.CTkFont(size=10), text_color=TEXT_SEC)
        self._orf_count_label.grid(row=1, column=0, sticky="w", padx=14, pady=(0, 4))

        # Listbox tarzı scrollable frame
        self._orf_listbox = ctk.CTkScrollableFrame(
            left, fg_color="transparent", scrollbar_button_color=BORDER)
        self._orf_listbox.grid(row=2, column=0, sticky="nsew", padx=8, pady=4)
        left.grid_columnconfigure(0, weight=1)

        # Sağ taraf
        right = ctk.CTkFrame(parent, fg_color="transparent")
        right.grid(row=0, column=1, sticky="nsew", padx=(4, 8), pady=8)
        right.grid_rowconfigure(1, weight=1)
        right.grid_columnconfigure(0, weight=1)

        # Üst: protein detayları
        info_frame = ctk.CTkFrame(right, fg_color=PANEL_BG, corner_radius=8)
        info_frame.grid(row=0, column=0, sticky="ew", pady=(0, 6))

        # Başlık + Akıllı Yorum butonu
        header_frame = ctk.CTkFrame(info_frame, fg_color="transparent")
        header_frame.pack(fill="x", padx=14, pady=(10, 4))

        ctk.CTkLabel(header_frame, text="📋  Protein Detayları",
                     font=ctk.CTkFont(size=13, weight="bold"),
                     text_color=TEXT_PRI).pack(side="left")

        self._btn_smart_interpret = ctk.CTkButton(
            header_frame,
            text="🔬  Akıllı Protein Yorumu (5 katmanlı)",
            command=self._open_smart_interpretation_window,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color="#00D9FF", hover_color="#00A0BB",
            text_color="#0D1117",
            corner_radius=6, height=30,
            state="disabled",  # Önce ORF seçilmeli
        )
        self._btn_smart_interpret.pack(side="right", padx=(0, 4))

        # 4 kart
        cards_frame = ctk.CTkFrame(info_frame, fg_color="transparent")
        cards_frame.pack(fill="x", padx=12, pady=(0, 8))
        self._prot_cards = {}
        for key, label, color in [
            ("length", "Uzunluk (AA)", "#00D9FF"),
            ("mw",     "MW (Da)",      "#9B59B6"),
            ("pi",     "pI",           "#F39C12"),
            ("gravy",  "GRAVY",        "#2ECC71"),
        ]:
            card = ctk.CTkFrame(cards_frame, fg_color=CARD_BG,
                                border_color=color, border_width=1, corner_radius=6)
            card.pack(side="left", padx=3, fill="both", expand=True)
            ctk.CTkLabel(card, text=label, font=ctk.CTkFont(size=9),
                         text_color=TEXT_SEC).pack(pady=(5, 0))
            v = ctk.CTkLabel(card, text="—",
                             font=ctk.CTkFont(size=15, weight="bold"),
                             text_color=color)
            v.pack(pady=(1, 5))
            self._prot_cards[key] = v

        # Protein dizisi gösterici
        seq_frame = ctk.CTkFrame(info_frame, fg_color=CARD_BG, corner_radius=6)
        seq_frame.pack(fill="x", padx=12, pady=(0, 8))
        ctk.CTkLabel(seq_frame, text="Protein Dizisi (10'arlı bloklar):",
                     font=ctk.CTkFont(size=10, weight="bold"),
                     text_color=TEXT_SEC).pack(anchor="w", padx=8, pady=(6, 2))
        self._prot_seq_text = ctk.CTkTextbox(
            seq_frame, height=70, fg_color=DARK_BG,
            font=("Consolas", 11), text_color=TEXT_PRI,
            wrap="word", border_color=BORDER, border_width=1)
        self._prot_seq_text.pack(fill="x", padx=8, pady=(0, 8))
        self._prot_seq_text.configure(state="disabled")

        # Alt: aminoasit kompozisyonu grafiği
        chart_frame = ctk.CTkFrame(right, fg_color=DARK_BG)
        chart_frame.grid(row=1, column=0, sticky="nsew")
        chart_frame.grid_rowconfigure(0, weight=1)
        chart_frame.grid_columnconfigure(0, weight=1)
        fig, ax = plt.subplots(figsize=(10, 4))
        fig.patch.set_facecolor(DARK_BG)
        ax.set_facecolor(PANEL_BG)
        canvas = FigureCanvasTkAgg(fig, master=chart_frame)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        self._aa_fig = fig
        self._aa_ax  = ax
        self._aa_canvas = canvas
        self._empty_ax(ax, canvas, "Bir ORF seçin veya analizi başlatın")

        # Yorumcu paneli (proteinler için)
        prot_interp_frame = ctk.CTkFrame(right, fg_color=PANEL_BG,
                                          corner_radius=8, height=130)
        prot_interp_frame.grid(row=2, column=0, sticky="ew", pady=(6, 0))
        prot_interp_frame.grid_propagate(False)
        prot_interp_frame.grid_columnconfigure(0, weight=1)

        ctk.CTkButton(
            prot_interp_frame, text="🔍 Bu Proteinleri Yorumla",
            command=self._show_protein_interpretation, height=32,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color="#1F6FEB", hover_color="#1A4F8A",
            corner_radius=6,
        ).grid(row=0, column=0, padx=10, pady=(8, 4), sticky="w")

        self._prot_interp_text = ctk.CTkTextbox(
            prot_interp_frame, height=80, fg_color=CARD_BG,
            font=("Segoe UI", 10), text_color=TEXT_PRI,
            wrap="word", border_color=BORDER, border_width=1,
        )
        self._prot_interp_text.grid(row=1, column=0, padx=10,
                                     pady=(0, 8), sticky="ew")
        self._prot_interp_text.insert(
            "1.0",
            "💡 Analiz sonrası butona basın — proteinlerinizin biyolojik "
            "özellikleri hakkında yorum alın."
        )
        self._prot_interp_text.configure(state="disabled")

        right.grid_rowconfigure(2, weight=0)
        parent.grid_columnconfigure(1, weight=1)

    def _populate_orf_listbox(self):
        """Sol kolondaki ORF listesini doldur."""
        for w in self._orf_listbox.winfo_children():
            w.destroy()

        orfs = self.controller.orf_results
        if not orfs:
            ctk.CTkLabel(self._orf_listbox, text="(ORF bulunamadı)",
                         text_color=TEXT_SEC).pack(pady=10)
            self._orf_count_label.configure(text="0 ORF")
            return

        self._orf_count_label.configure(
            text=f"{len(orfs)} ORF bulundu", text_color="#3FB950")

        # Uzunluğa göre sırala (büyükten küçüğe)
        sorted_orfs = sorted(enumerate(orfs),
                             key=lambda x: x[1].protein_length or 0,
                             reverse=True)

        for idx, orf in sorted_orfs[:200]:  # ilk 200 göster (performans)
            strand_icon = "▶" if orf.strand == '+' else "◀"
            label_text = (f"{strand_icon} ORF {idx+1}\n"
                          f"  {orf.protein_length} AA  •  "
                          f"frame {orf.frame}  •  pI {orf.pI:.1f}")

            btn = ctk.CTkButton(
                self._orf_listbox, text=label_text,
                anchor="w", height=46,
                font=ctk.CTkFont(size=10),
                fg_color=CARD_BG, hover_color="#1F6FEB",
                text_color=TEXT_PRI,
                command=lambda i=idx: self._show_orf_details(i))
            btn.pack(fill="x", padx=4, pady=2)

    def _show_orf_details(self, idx: int):
        """Seçilen ORF'nin detaylarını göster."""
        orfs = self.controller.orf_results
        if idx >= len(orfs):
            return
        orf = orfs[idx]
        self._selected_orf_index = idx

        # ORF seçildiğinde Akıllı Yorum butonunu aktif et
        if hasattr(self, '_btn_smart_interpret'):
            self._btn_smart_interpret.configure(state="normal")

        # Kartları güncelle
        self._prot_cards["length"].configure(text=str(orf.protein_length))
        self._prot_cards["mw"].configure(text=f"{orf.mol_weight:,.1f}")
        self._prot_cards["pi"].configure(text=f"{orf.pI:.2f}")
        self._prot_cards["gravy"].configure(text=f"{orf.gravy:+.3f}")

        # Diziyi 10'arlı bloklar halinde göster
        seq = orf.protein_seq or ""
        formatted = ""
        for i in range(0, len(seq), 60):
            chunk = seq[i:i+60]
            grouped = " ".join(chunk[j:j+10] for j in range(0, len(chunk), 10))
            formatted += f"{i+1:>5}  {grouped}\n"

        self._prot_seq_text.configure(state="normal")
        self._prot_seq_text.delete("1.0", "end")
        self._prot_seq_text.insert("1.0", formatted)
        self._prot_seq_text.configure(state="disabled")

        # Aminoasit kompozisyonu grafiği
        self._draw_aa_composition(orf.aa_composition or {},
                                  title=f"ORF {idx+1} — Aminoasit Kompozisyonu")

    def _open_smart_interpretation_window(self):
        """Akıllı protein yorumunu modal popup pencerede aç."""
        idx = getattr(self, '_selected_orf_index', None)
        if idx is None:
            messagebox.showinfo("Önce ORF Seç",
                                "Lütfen önce sol panelden bir ORF seçin.")
            return

        orfs = self.controller.orf_results
        if idx >= len(orfs):
            return
        orf = orfs[idx]

        # Yorum üret
        try:
            from protein_interpreter import interpret_orf
            interpretation = interpret_orf(orf)
        except ImportError:
            messagebox.showerror(
                "Modül Bulunamadı",
                "protein_interpreter.py dosyası bulunamadı.\n\n"
                "Lütfen bu dosyayı proje klasörüne kopyalayın.")
            return
        except Exception as exc:
            messagebox.showerror("Hata", f"Yorum üretilirken hata: {exc}")
            return

        # ═══════ MODAL POPUP PENCERE ═══════
        popup = ctk.CTkToplevel(self)
        popup.title(f"🔬 Akıllı Protein Yorumu — ORF {idx+1}")
        popup.geometry("780x720")
        popup.configure(fg_color=DARK_BG)

        # Pencereyi ana pencerenin üstünde tut
        popup.transient(self)
        popup.grab_set()

        # Pencere ortala
        popup.update_idletasks()
        x = self.winfo_x() + (self.winfo_width() - 780) // 2
        y = self.winfo_y() + (self.winfo_height() - 720) // 2
        popup.geometry(f"+{x}+{y}")

        # Üst başlık paneli
        header = ctk.CTkFrame(popup, fg_color=PANEL_BG, height=70,
                              corner_radius=0)
        header.pack(fill="x")
        header.pack_propagate(False)

        title_label = ctk.CTkLabel(
            header,
            text=f"🔬  Akıllı Protein Analizi — ORF #{idx+1}",
            font=ctk.CTkFont(size=18, weight="bold"),
            text_color="#00D9FF",
        )
        title_label.pack(side="left", padx=20, pady=14)

        subtitle = ctk.CTkLabel(
            header,
            text=f"{orf.protein_length} AA  •  "
                 f"{orf.mol_weight:,.0f} Da  •  "
                 f"pI {orf.pI:.2f}  •  GRAVY {orf.gravy:+.3f}",
            font=ctk.CTkFont(size=11),
            text_color=TEXT_SEC,
        )
        subtitle.pack(side="left", padx=(0, 20), pady=14)

        # İçerik metni (kaydırılabilir)
        content_frame = ctk.CTkFrame(popup, fg_color=DARK_BG)
        content_frame.pack(fill="both", expand=True, padx=14, pady=(8, 8))

        text_widget = ctk.CTkTextbox(
            content_frame,
            fg_color=PANEL_BG,
            font=("Consolas", 11),
            text_color=TEXT_PRI,
            wrap="word",
            border_color="#00D9FF",
            border_width=1,
            corner_radius=6,
        )
        text_widget.pack(fill="both", expand=True)
        text_widget.insert("1.0", interpretation)
        text_widget.configure(state="disabled")

        # Alt buton paneli
        button_frame = ctk.CTkFrame(popup, fg_color=DARK_BG)
        button_frame.pack(fill="x", padx=14, pady=(0, 12))

        # Kopyala butonu
        def copy_to_clipboard():
            self.clipboard_clear()
            self.clipboard_append(interpretation)
            copy_btn.configure(text="✓  Kopyalandı!")
            popup.after(1500, lambda: copy_btn.configure(
                text="📋  Panoya Kopyala"))

        copy_btn = ctk.CTkButton(
            button_frame, text="📋  Panoya Kopyala",
            command=copy_to_clipboard, height=34,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color=CARD_BG, hover_color="#1F6FEB",
            corner_radius=6,
        )
        copy_btn.pack(side="left", padx=(0, 8))

        # Dosyaya kaydet butonu
        def save_to_file():
            from tkinter import filedialog
            path = filedialog.asksaveasfilename(
                title="Yorumu Kaydet",
                defaultextension=".txt",
                filetypes=[("Metin Dosyası", "*.txt"),
                           ("Tüm Dosyalar", "*.*")],
                initialfile=f"akilli_yorum_ORF_{idx+1}.txt",
                parent=popup)
            if path:
                with open(path, "w", encoding="utf-8") as f:
                    f.write(interpretation)
                messagebox.showinfo(
                    "Kaydedildi",
                    f"Yorum başarıyla kaydedildi:\n{path}",
                    parent=popup)

        save_btn = ctk.CTkButton(
            button_frame, text="💾  Dosyaya Kaydet",
            command=save_to_file, height=34,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color=CARD_BG, hover_color="#1F6FEB",
            corner_radius=6,
        )
        save_btn.pack(side="left", padx=(0, 8))

        # Kapat butonu
        close_btn = ctk.CTkButton(
            button_frame, text="✖  Kapat",
            command=popup.destroy, height=34,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color="#E74C3C", hover_color="#A82828",
            corner_radius=6,
        )
        close_btn.pack(side="right")

        # ESC tuşu ile kapat
        popup.bind("<Escape>", lambda e: popup.destroy())

        # Pencereye odaklan
        popup.focus_set()

    def _draw_aa_composition(self, composition: dict, title="Aminoasit Kompozisyonu"):
        ax = self._aa_ax
        ax.clear()
        ax.set_facecolor(PANEL_BG)
        self._aa_fig.patch.set_facecolor(DARK_BG)

        if not composition:
            self._empty_ax(ax, self._aa_canvas, "AA verisi yok")
            return

        # Kanonik 20 AA sırası
        aa_order = list("ARNDCEQGHILKMFPSTWYV")
        counts   = [composition.get(aa, 0) for aa in aa_order]
        colors   = [AA_GROUP_COLORS.get(aa, "#888") for aa in aa_order]
        labels   = [f"{aa}\n({AA_NAMES.get(aa, ('?', '?'))[0]})" for aa in aa_order]

        bars = ax.bar(range(len(aa_order)), counts, color=colors,
                      edgecolor="none", alpha=0.9)
        total = sum(counts) or 1
        for bar, c in zip(bars, counts):
            if c > 0:
                pct = c / total * 100
                ax.text(bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + max(counts) * 0.01,
                        f"{pct:.1f}%", ha="center", va="bottom",
                        color=TEXT_SEC, fontsize=8)

        ax.set_xticks(range(len(aa_order)))
        ax.set_xticklabels(labels, color=TEXT_PRI, fontsize=9)
        ax.set_ylabel("Sayı", color=TEXT_SEC, fontsize=10)
        ax.set_title(title, color=TEXT_PRI, fontsize=12,
                     fontweight="bold", pad=10)
        ax.tick_params(colors=TEXT_SEC)
        for sp in ax.spines.values():
            sp.set_color(BORDER)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        # Renk açıklaması (alt)
        legend_handles = [
            Patch(facecolor="#A6CEE3", label="Hidrofobik (AVLIM)"),
            Patch(facecolor="#1F78B4", label="Aromatik (FWY)"),
            Patch(facecolor="#B2DF8A", label="Polar (STNQ)"),
            Patch(facecolor="#33A02C", label="Özel (CGP)"),
            Patch(facecolor="#FB9A99", label="Negatif (DE)"),
            Patch(facecolor="#E31A1C", label="Pozitif (KRH)"),
        ]
        ax.legend(handles=legend_handles, loc="upper right",
                  facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, fontsize=8, ncol=2)
        self._aa_fig.tight_layout()
        self._aa_canvas.draw()

    def _show_protein_interpretation(self):
        if not self.controller.orf_results:
            messagebox.showinfo("Önce Analiz",
                                "Lütfen önce bir analiz çalıştırın.")
            return
        orf_sum = self.controller.last_summary.get("orf_summary", {})
        text = interpret_protein_stats(orf_sum)
        self._prot_interp_text.configure(state="normal")
        self._prot_interp_text.delete("1.0", "end")
        self._prot_interp_text.insert("1.0", text)
        self._prot_interp_text.configure(state="disabled")

    def _show_category_interpretation(self):
        if not self.controller.results:
            messagebox.showinfo("Önce Analiz",
                                "Lütfen önce bir analiz çalıştırın.")
            return
        text = interpret_category_chart(self.controller.last_summary)
        self._cat_interp_text.configure(state="normal")
        self._cat_interp_text.delete("1.0", "end")
        self._cat_interp_text.insert("1.0", text)
        self._cat_interp_text.configure(state="disabled")

    # ── KATEGORİ FİLTRESİ ───────────────────────────────────────────────────

    def _populate_category_list(self):
        for w in self._cat_scroll.winfo_children():
            w.destroy()
        self._category_vars = {}
        cats = self.controller.get_motif_categories()
        if not cats:
            ctk.CTkLabel(self._cat_scroll, text="(motif yüklenmedi)",
                         text_color=TEXT_SEC).pack(pady=10)
            return
        for cat in sorted(cats.keys()):
            count = cats[cat]
            color = CATEGORY_COLORS.get(cat, "#888")
            var = ctk.BooleanVar(value=True)
            self._category_vars[cat] = var
            row_f = ctk.CTkFrame(self._cat_scroll, fg_color="transparent")
            row_f.pack(anchor="w", fill="x", pady=2)
            c = tk.Canvas(row_f, width=14, height=14,
                          bg=PANEL_BG, highlightthickness=0)
            c.pack(side="left", padx=(0, 6))
            c.create_rectangle(1, 1, 13, 13, fill=color, outline="")
            ctk.CTkCheckBox(row_f, text=f"{cat}  ({count})", variable=var,
                            font=ctk.CTkFont(size=11),
                            checkbox_height=18, checkbox_width=18, height=24
                            ).pack(side="left", anchor="w")
        total = sum(cats.values())
        self._cat_status_label.configure(
            text=f"✓ {total} motif, {len(cats)} kategori",
            text_color="#3FB950")

    def _select_all_categories(self):
        for v in self._category_vars.values():
            v.set(True)

    def _deselect_all_categories(self):
        for v in self._category_vars.values():
            v.set(False)

    def _get_selected_categories(self):
        return [cat for cat, v in self._category_vars.items() if v.get()]

    def _make_fig(self, parent, canvas_attr):
        frame = ctk.CTkFrame(parent, fg_color=DARK_BG)
        frame.grid(row=0, column=0, sticky="nsew")
        frame.grid_rowconfigure(0, weight=1)
        frame.grid_columnconfigure(0, weight=1)
        fig, ax = plt.subplots(figsize=(12, 4.5))
        fig.patch.set_facecolor(DARK_BG)
        ax.set_facecolor(PANEL_BG)
        canvas = FigureCanvasTkAgg(fig, master=frame)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        setattr(self, canvas_attr, canvas)
        self._empty_ax(ax, canvas)
        return fig, ax

    def _empty_ax(self, ax, canvas, msg="Analiz bekleniyor…"):
        ax.clear()
        ax.set_facecolor(PANEL_BG)
        ax.text(0.5, 0.5, msg, ha="center", va="center",
                color=TEXT_SEC, fontsize=12, transform=ax.transAxes)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(BORDER)
        canvas.draw()

    # ── ADIM 8: AKILLI YORUMCU BUTONLU FIG WIDGET ───────────────────────────

    def _make_fig_with_interpreter(self, parent, canvas_attr,
                                    interp_label_attr, btn_text, btn_cmd):
        """Grafik + altında 'Yorumla' butonu + sonuç paneli."""
        outer = ctk.CTkFrame(parent, fg_color=DARK_BG)
        outer.grid(row=0, column=0, sticky="nsew")
        outer.grid_rowconfigure(0, weight=1)
        outer.grid_columnconfigure(0, weight=1)

        # Grafik alanı
        chart_frame = ctk.CTkFrame(outer, fg_color=DARK_BG)
        chart_frame.grid(row=0, column=0, sticky="nsew")
        chart_frame.grid_rowconfigure(0, weight=1)
        chart_frame.grid_columnconfigure(0, weight=1)

        fig, ax = plt.subplots(figsize=(12, 4.2))
        fig.patch.set_facecolor(DARK_BG)
        ax.set_facecolor(PANEL_BG)
        canvas = FigureCanvasTkAgg(fig, master=chart_frame)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        setattr(self, canvas_attr, canvas)
        self._empty_ax(ax, canvas)

        # Alt panel: yorumcu butonu + metin alanı
        bottom = ctk.CTkFrame(outer, fg_color=PANEL_BG, corner_radius=8,
                              height=160)
        bottom.grid(row=1, column=0, sticky="ew", pady=(6, 0))
        bottom.grid_propagate(False)
        bottom.grid_columnconfigure(0, weight=1)

        btn = ctk.CTkButton(
            bottom, text=btn_text, command=btn_cmd, height=32,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color="#1F6FEB", hover_color="#1A4F8A",
            corner_radius=6,
        )
        btn.grid(row=0, column=0, padx=10, pady=(8, 4), sticky="w")

        # Sonuç metni
        text_widget = ctk.CTkTextbox(
            bottom, height=110, fg_color=CARD_BG,
            font=("Segoe UI", 10), text_color=TEXT_PRI,
            wrap="word", border_color=BORDER, border_width=1,
        )
        text_widget.grid(row=1, column=0, padx=10, pady=(0, 8), sticky="ew")
        text_widget.insert(
            "1.0",
            "💡 Analiz tamamlandıktan sonra yukarıdaki butona basarak "
            "grafiğin nasıl yorumlanacağını öğrenebilirsiniz."
        )
        text_widget.configure(state="disabled")
        setattr(self, interp_label_attr, text_widget)

        return fig, ax

    def _show_track_interpretation(self):
        if not self.controller.results:
            messagebox.showinfo("Önce Analiz",
                                "Lütfen önce bir analiz çalıştırın.")
            return
        text = interpret_track_view(
            self.controller.last_summary,
            self.controller.seq_stats)
        self._update_interpreter("track_interp_label", text)

    def _show_entropy_interpretation(self):
        if not self.controller.results:
            messagebox.showinfo("Önce Analiz",
                                "Lütfen önce bir analiz çalıştırın.")
            return
        text = interpret_entropy(
            self.controller.last_summary,
            self.controller.seq_stats)
        self._update_interpreter("ent_interp_label", text)

    def _show_pie_interpretation(self):
        if not self.controller.results:
            messagebox.showinfo("Önce Analiz",
                                "Lütfen önce bir analiz çalıştırın.")
            return
        text = interpret_pie_chart(self.controller.last_summary)
        self._update_interpreter("pie_interp_label", text)

    def _update_interpreter(self, attr_name: str, text: str):
        widget = getattr(self, attr_name)
        widget.configure(state="normal")
        widget.delete("1.0", "end")
        widget.insert("1.0", text)
        widget.configure(state="disabled")

    # ── ADIM 8: YARDIM SEKMESİ ──────────────────────────────────────────────

    # ════════════════════════════════════════════════════════════════════════
    # 🌐 ÇOKLU KARŞILAŞTIRMA SEKMESİ
    # ════════════════════════════════════════════════════════════════════════

    def _build_comparison_tab(self, parent):
        """Çoklu FASTA karşılaştırma sekmesi: 3 alt görünüm."""
        outer = ctk.CTkFrame(parent, fg_color="transparent")
        outer.grid(row=0, column=0, sticky="nsew", padx=4, pady=4)
        outer.grid_rowconfigure(1, weight=1)
        outer.grid_columnconfigure(0, weight=1)

        # ════════ ÜST: DOSYA YÖNETİM PANELİ ════════
        upload_frame = ctk.CTkFrame(outer, fg_color=PANEL_BG, corner_radius=8)
        upload_frame.grid(row=0, column=0, sticky="ew", pady=(0, 6))

        # Başlık
        title_row = ctk.CTkFrame(upload_frame, fg_color="transparent")
        title_row.pack(fill="x", padx=12, pady=(8, 4))

        ctk.CTkLabel(
            title_row,
            text="🌐  Çoklu FASTA Karşılaştırma",
            font=ctk.CTkFont(size=14, weight="bold"),
            text_color="#00D9FF",
        ).pack(side="left")

        ctk.CTkLabel(
            title_row,
            text="2-10 dizi yükleyebilirsin",
            font=ctk.CTkFont(size=10),
            text_color=TEXT_SEC,
        ).pack(side="left", padx=(10, 0))

        # Buton satırı
        btn_row = ctk.CTkFrame(upload_frame, fg_color="transparent")
        btn_row.pack(fill="x", padx=12, pady=(0, 6))

        ctk.CTkButton(
            btn_row, text="➕  FASTA Ekle",
            command=self._cmp_add_fasta, height=32,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color="#2ECC71", hover_color="#239A55",
            corner_radius=6, width=130,
        ).pack(side="left", padx=(0, 6))

        ctk.CTkButton(
            btn_row, text="🗑️  Tümünü Sil",
            command=self._cmp_clear_all, height=32,
            font=ctk.CTkFont(size=11),
            fg_color=CARD_BG, hover_color="#A82828",
            corner_radius=6, width=120,
        ).pack(side="left", padx=(0, 6))

        ctk.CTkButton(
            btn_row, text="▶  KARŞILAŞTIR",
            command=self._cmp_run_comparison, height=32,
            font=ctk.CTkFont(size=11, weight="bold"),
            fg_color="#1F6FEB", hover_color="#1A4F8A",
            corner_radius=6, width=140,
        ).pack(side="left", padx=(0, 6))

        # Dosya listesi (kaydırılabilir)
        list_frame = ctk.CTkScrollableFrame(
            upload_frame, fg_color=DARK_BG,
            height=110, corner_radius=6,
        )
        list_frame.pack(fill="x", padx=12, pady=(0, 10))
        self._cmp_list_frame = list_frame
        self._cmp_refresh_list()

        # ════════ ALT: 3 SEKMELİK GÖRÜNÜM ════════
        sub_tabs = ctk.CTkTabview(
            outer, fg_color=PANEL_BG,
            segmented_button_fg_color=CARD_BG,
            segmented_button_selected_color="#00D9FF",
        )
        sub_tabs.grid(row=1, column=0, sticky="nsew")

        st1 = sub_tabs.add("📊  Karşılaştırma Tablosu")
        st2 = sub_tabs.add("🗺️  Yan Yana Track View")
        st3 = sub_tabs.add("🧬  Çoklu Hizalama (MSA)")

        for st in [st1, st2, st3]:
            st.grid_rowconfigure(0, weight=1)
            st.grid_columnconfigure(0, weight=1)

        self._build_cmp_table_tab(st1)
        self._build_cmp_track_tab(st2)
        self._build_cmp_msa_tab(st3)

    def _cmp_refresh_list(self):
        """Yüklenen dosya listesini güncelle."""
        # Eski içeriği temizle
        for w in self._cmp_list_frame.winfo_children():
            w.destroy()

        if not self._comparison_datasets:
            ctk.CTkLabel(
                self._cmp_list_frame,
                text="Henüz dosya yüklenmedi.\n"
                     "▲ Yukarıdaki '➕ FASTA Ekle' butonu ile en az 2 dizi yükle.",
                font=ctk.CTkFont(size=11),
                text_color=TEXT_SEC,
                justify="center",
            ).pack(pady=20)
            return

        for i, ds in enumerate(self._comparison_datasets):
            row = ctk.CTkFrame(self._cmp_list_frame, fg_color=CARD_BG,
                               corner_radius=4)
            row.pack(fill="x", padx=4, pady=2)

            # Renk göstergesi (sıraya göre)
            colors = ["#E74C3C", "#3498DB", "#2ECC71", "#F39C12",
                      "#9B59B6", "#00D9FF", "#FF6B9D", "#E67E22",
                      "#F1C40F", "#34495E"]
            color = colors[i % len(colors)]

            indicator = ctk.CTkFrame(row, fg_color=color,
                                      width=6, corner_radius=2)
            indicator.pack(side="left", fill="y", padx=(4, 6), pady=4)

            # Dosya bilgisi
            info = ctk.CTkLabel(
                row,
                text=f"#{i+1}  {ds['name']}  •  {ds['stats']['length']:,} bp"
                     f"  •  GC %{ds['stats']['gc_content']*100:.1f}",
                font=ctk.CTkFont(size=10),
                text_color=TEXT_PRI,
                anchor="w",
            )
            info.pack(side="left", fill="x", expand=True, padx=4)

            # Sil butonu
            ctk.CTkButton(
                row, text="✖", width=28, height=24,
                font=ctk.CTkFont(size=11),
                fg_color="transparent", hover_color="#E74C3C",
                text_color=TEXT_SEC,
                command=lambda idx=i: self._cmp_remove_dataset(idx),
            ).pack(side="right", padx=4)

    def _cmp_add_fasta(self):
        """Yeni FASTA dosyası yükle ve analiz et."""
        if len(self._comparison_datasets) >= 10:
            messagebox.showwarning("Limit",
                                   "Maksimum 10 dosya karşılaştırılabilir.")
            return

        path = filedialog.askopenfilename(
            title="Karşılaştırma için FASTA Seç",
            filetypes=[("FASTA", "*.fa *.fasta *.fna *.ffn *.faa"),
                       ("Tüm Dosyalar", "*.*")])
        if not path:
            return

        # Yeni MainController instance ile analiz et
        try:
            from main_controller import MainController
            ctrl = MainController()
            stats = ctrl.load_sequence(path)

            # Mevcut motif varsa onu da yükle
            if self.motif_path:
                try:
                    ctrl.load_motifs(self.motif_path)
                except Exception:
                    pass

            # Hızlı analiz (basit varsayılanlarla)
            params = self._cmp_get_quick_params()
            ctrl.run_analysis(params)

            # Dataset olarak kaydet
            seq_str = "".join(ctrl.sequences[0][1].tolist())
            self._comparison_datasets.append({
                "name": os.path.basename(path),
                "path": path,
                "controller": ctrl,
                "results": ctrl.results,
                "stats": stats,
                "sequence": seq_str,
            })

            self._cmp_refresh_list()
            messagebox.showinfo(
                "Eklendi",
                f"✓ {os.path.basename(path)} yüklendi ve analiz edildi.\n\n"
                f"Toplam dosya: {len(self._comparison_datasets)}")

        except Exception as exc:
            messagebox.showerror("Hata",
                                 f"FASTA yüklenirken hata: {exc}")

    def _cmp_get_quick_params(self):
        """Karşılaştırma için hızlı varsayılan parametreler."""
        return {
            "find_ssr": True, "ssr_min_unit": 1, "ssr_max_unit": 6,
            "ssr_min_copies": 3,
            "find_minisatellite": True, "mini_min_unit": 10, "mini_max_unit": 30,
            "mini_min_copies": 2,
            "find_lcr": True, "lcr_window": 50, "lcr_step": 10,
            "find_inverted": True, "inv_min_arm": 6, "inv_max_arm": 30,
            "inv_max_spacer": 15,
            "find_palindrome": True, "pal_min_len": 4, "pal_max_len": 20,
            "pal_max_spc": 8,
            "find_dispersed": False,  # Yavaş — varsayılan kapalı
            "find_segmental": False,
            "find_interspersed": True,
            "find_orf": True, "orf_require_start": True,
            "orf_both_strands": True, "orf_min_aa": 50,
            "find_restriction_sites": True,
            "mismatch_threshold": 0.10, "p_threshold": 0.05,
            "entropy_threshold": 1.5,
        }

    def _cmp_remove_dataset(self, idx: int):
        """Bir dataset'i listeden çıkar."""
        if 0 <= idx < len(self._comparison_datasets):
            self._comparison_datasets.pop(idx)
            self._cmp_refresh_list()

    def _cmp_clear_all(self):
        """Tüm karşılaştırma datasetlerini sil."""
        if not self._comparison_datasets:
            return
        if messagebox.askyesno(
            "Onayla",
            f"{len(self._comparison_datasets)} dosya silinecek. Emin misin?"):
            self._comparison_datasets.clear()
            self._cmp_refresh_list()
            self._cmp_clear_results()

    def _cmp_clear_results(self):
        """Karşılaştırma sonuçlarını temizle."""
        # Tablo temizle
        if hasattr(self, '_cmp_table_tree'):
            self._cmp_table_tree.delete(*self._cmp_table_tree.get_children())
        # Grafikler temizle
        for attr, canvas_attr in [('_cmp_track_ax', '_cmp_track_canvas'),
                                   ('_cmp_msa_ax', '_cmp_msa_canvas')]:
            if hasattr(self, attr):
                self._empty_ax(getattr(self, attr), getattr(self, canvas_attr),
                                "Karşılaştırma için ▶ KARŞILAŞTIR'a basın")

    def _cmp_run_comparison(self):
        """3 görünümün hepsini güncelle + akıllı yorumları çağır."""
        if len(self._comparison_datasets) < 2:
            messagebox.showwarning(
                "Yetersiz Dosya",
                "Karşılaştırma için en az 2 dosya gerekli.")
            return

        try:
            from comparison_engine import (
                compare_summary, find_common_repeats, multi_align,
                compute_pairwise_identity, find_conserved_regions,
                interpret_comparison_table, interpret_track_view,
                interpret_msa,
            )

            # 1. TABLO + Yorum
            summary = compare_summary(self._comparison_datasets)
            self._cmp_update_table(summary)

            identity_matrix = compute_pairwise_identity(
                self._comparison_datasets)
            table_yorum = interpret_comparison_table(
                self._comparison_datasets, identity_matrix)
            self._cmp_set_text(self._cmp_table_interp, table_yorum)

            # 2. TRACK VIEW + Yorum (korunmuş bölgelerle)
            conserved = find_conserved_regions(self._comparison_datasets)
            self._cmp_draw_tracks(conserved)
            track_yorum = interpret_track_view(
                self._comparison_datasets, conserved)
            self._cmp_set_text(self._cmp_track_interp, track_yorum)

            # 3. MSA + Yorum
            sequences = [(d["name"], d["sequence"])
                          for d in self._comparison_datasets]
            msa = multi_align(sequences, max_display_len=300)
            self._cmp_draw_msa(msa)
            msa_yorum = interpret_msa(msa, sequences)
            self._cmp_set_text(self._cmp_msa_interp, msa_yorum)

            messagebox.showinfo(
                "Tamamlandı ✓",
                f"{len(self._comparison_datasets)} dosya karşılaştırıldı.\n\n"
                "Her sekmede:\n"
                "  📊 Tablo + akıllı yorum\n"
                "  🗺️ Yan yana track + korunmuş bölgeler\n"
                "  🧬 MSA + kodon analizi")

        except Exception as exc:
            import traceback
            traceback.print_exc()
            messagebox.showerror("Hata",
                                 f"Karşılaştırma sırasında hata: {exc}")

    def _cmp_set_text(self, widget, text):
        """Yorum metni güncelleme yardımcısı."""
        widget.configure(state="normal")
        widget.delete("1.0", "end")
        widget.insert("1.0", text)
        widget.configure(state="disabled")

    # ── ALT SEKME 1: KARŞILAŞTIRMA TABLOSU ──────────────────────────────

    def _build_cmp_table_tab(self, parent):
        wrap = ctk.CTkFrame(parent, fg_color=DARK_BG)
        wrap.grid(row=0, column=0, sticky="nsew", padx=4, pady=4)
        wrap.grid_rowconfigure(0, weight=2)  # Tablo daha büyük
        wrap.grid_rowconfigure(1, weight=1)  # Yorum panel
        wrap.grid_columnconfigure(0, weight=1)

        # ── ÜST: TABLO ──────────────────────────────────────────────────
        tree_frame = ctk.CTkFrame(wrap, fg_color=PANEL_BG)
        tree_frame.grid(row=0, column=0, sticky="nsew", pady=(0, 6))
        tree_frame.grid_rowconfigure(0, weight=1)
        tree_frame.grid_columnconfigure(0, weight=1)

        self._cmp_table_tree = ttk.Treeview(
            tree_frame, show="headings", style="Dark.Treeview",
        )

        sy = ttk.Scrollbar(tree_frame, orient="vertical",
                           command=self._cmp_table_tree.yview)
        self._cmp_table_tree.configure(yscrollcommand=sy.set)
        self._cmp_table_tree.grid(row=0, column=0, sticky="nsew")
        sy.grid(row=0, column=1, sticky="ns")

        # Stil tagleri
        self._cmp_table_tree.tag_configure(
            "best", background="#1A4F8A", foreground="#00D9FF")
        self._cmp_table_tree.tag_configure(
            "even", background="#1A1F26")

        # ── ALT: AKILLI YORUM PANELİ ───────────────────────────────────
        interp_frame = ctk.CTkFrame(wrap, fg_color=PANEL_BG, corner_radius=8,
                                     border_color="#00D9FF", border_width=1)
        interp_frame.grid(row=1, column=0, sticky="nsew")

        ctk.CTkLabel(
            interp_frame,
            text="🔍  Akıllı Karşılaştırma Yorumu",
            font=ctk.CTkFont(size=12, weight="bold"),
            text_color="#00D9FF",
        ).pack(anchor="w", padx=10, pady=(8, 2))

        self._cmp_table_interp = ctk.CTkTextbox(
            interp_frame,
            fg_color=DARK_BG,
            font=("Consolas", 10),
            text_color=TEXT_PRI,
            wrap="word",
            border_color=BORDER, border_width=1,
        )
        self._cmp_table_interp.pack(fill="both", expand=True,
                                     padx=10, pady=(0, 10))
        self._cmp_table_interp.insert(
            "1.0",
            "💡 Karşılaştırma çalıştırıldığında burada otomatik analiz görünür:\n"
            "  • En benzer / en farklı çift\n"
            "  • Evrimsel mesafe yorumu\n"
            "  • Genom tipi imzası tespiti\n"
            "  • Öne çıkan bulgular"
        )
        self._cmp_table_interp.configure(state="disabled")

    def _cmp_update_table(self, summary):
        """Tablo verisini güncelle."""
        tree = self._cmp_table_tree
        tree.delete(*tree.get_children())

        names = summary["names"]
        # Kolonları ayarla
        cols = ("Özellik",) + tuple(names)
        tree["columns"] = cols
        tree.column("#0", width=0, stretch=False)
        tree.heading("Özellik", text="📋  Özellik")
        tree.column("Özellik", width=200, anchor="w", minwidth=180)
        for n in names:
            tree.heading(n, text=n)
            tree.column(n, width=140, anchor="center", minwidth=100)

        # Satırları ekle
        for i, row in enumerate(summary["rows"]):
            label = row["label"]
            values = row["values"]
            raw = row.get("raw", [])
            highlight = row.get("highlight")

            # En yüksek değeri bul (eğer highlight = "max")
            best_idx = -1
            if highlight == "max" and raw:
                try:
                    max_val = max(raw)
                    if max_val > 0:
                        best_idx = raw.index(max_val)
                except (ValueError, TypeError):
                    pass

            tags = ["even"] if i % 2 == 0 else []
            row_values = [label] + list(values)

            iid = tree.insert("", "end", values=row_values, tags=tags)

    # ── ALT SEKME 2: YAN YANA TRACK VIEW ────────────────────────────────

    def _build_cmp_track_tab(self, parent):
        wrap = ctk.CTkFrame(parent, fg_color=DARK_BG)
        wrap.grid(row=0, column=0, sticky="nsew", padx=4, pady=4)
        wrap.grid_rowconfigure(0, weight=2)  # Grafik
        wrap.grid_rowconfigure(1, weight=1)  # Yorum
        wrap.grid_columnconfigure(0, weight=1)

        # Grafik
        chart_frame = ctk.CTkFrame(wrap, fg_color=DARK_BG)
        chart_frame.grid(row=0, column=0, sticky="nsew", pady=(0, 6))
        chart_frame.grid_rowconfigure(0, weight=1)
        chart_frame.grid_columnconfigure(0, weight=1)

        fig, ax = plt.subplots(figsize=(12, 6))
        fig.patch.set_facecolor(DARK_BG)
        ax.set_facecolor(PANEL_BG)
        canvas = FigureCanvasTkAgg(fig, master=chart_frame)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        self._cmp_track_fig = fig
        self._cmp_track_ax = ax
        self._cmp_track_canvas = canvas
        self._empty_ax(ax, canvas, "Karşılaştırma için ▶ KARŞILAŞTIR'a basın")

        # Yorum paneli
        interp_frame = ctk.CTkFrame(wrap, fg_color=PANEL_BG, corner_radius=8,
                                     border_color="#00D9FF", border_width=1)
        interp_frame.grid(row=1, column=0, sticky="nsew")

        ctk.CTkLabel(
            interp_frame,
            text="🔍  Track View Yorumu",
            font=ctk.CTkFont(size=12, weight="bold"),
            text_color="#00D9FF",
        ).pack(anchor="w", padx=10, pady=(8, 2))

        self._cmp_track_interp = ctk.CTkTextbox(
            interp_frame,
            fg_color=DARK_BG,
            font=("Consolas", 10),
            text_color=TEXT_PRI,
            wrap="word",
            border_color=BORDER, border_width=1,
        )
        self._cmp_track_interp.pack(fill="both", expand=True,
                                     padx=10, pady=(0, 10))
        self._cmp_track_interp.insert(
            "1.0",
            "💡 Yan yana track görünümünden çıkacak yorum:\n"
            "  • Tüm dizilerde korunmuş bölgeler (kırmızı çizgiler)\n"
            "  • Türe özgü tekrarlar\n"
            "  • Evrimsel çıkarımlar"
        )
        self._cmp_track_interp.configure(state="disabled")

    def _cmp_draw_tracks(self, conserved=None):
        """Yan yana track görünümü çiz + korunmuş bölgeleri dikey çizgilerle vurgula."""
        ax = self._cmp_track_ax
        ax.clear()
        ax.set_facecolor("#0D1117")
        self._cmp_track_fig.patch.set_facecolor(DARK_BG)

        datasets = self._comparison_datasets
        n = len(datasets)
        if n == 0:
            self._empty_ax(ax, self._cmp_track_canvas, "Veri yok")
            return

        # Renkler (her tekrar tipi için)
        type_colors = {
            RepeatType.SSR: "#E74C3C",
            RepeatType.MINISATELLITE: "#F39C12",
            RepeatType.LCR: "#9B59B6",
            RepeatType.INTERSPERSED: "#3498DB",
            RepeatType.INVERTED: "#2ECC71",
            RepeatType.PALINDROME: "#F1C40F",
            RepeatType.DISPERSED: "#E67E22",
            RepeatType.SEGMENTAL: "#FF6B9D",
            RepeatType.ORF: "#00D9FF",
        }

        # Her dataset için bir satır
        max_len = max(d["stats"]["length"] for d in datasets)

        for i, d in enumerate(datasets):
            y_base = n - 1 - i  # Yukarıdan aşağı: 1. sıradaki en üstte
            seq_len = d["stats"]["length"]

            # Arkaplan çubuğu (dizi uzunluğu)
            ax.barh(y_base, seq_len, left=0, height=0.6,
                    color="#21262D", edgecolor="#30363D", linewidth=0.5,
                    zorder=1)

            # Tekrarları çiz
            for r in d["results"]:
                color = type_colors.get(r.repeat_type, "#888")
                width = max(r.end_pos - r.start_pos, max_len * 0.001)
                ax.barh(y_base, width, left=r.start_pos, height=0.5,
                        color=color, alpha=0.85, edgecolor="none",
                        zorder=2)

        # ═══════ KORUNMUŞ BÖLGELERİ DİKEY ÇİZGİLERLE VURGULA ═══════
        if conserved:
            # Sadece TÜM dizilerde olan (tam korunmuş) bölgeler
            fully_conserved = [c for c in conserved
                                if c["n_datasets"] == n]

            for c in fully_conserved:
                # Pozisyon relatif (0-1000 ölçek), gerçek pozisyona çevir
                rel_pos = c["position"] / 1000.0
                x_pos = rel_pos * max_len

                # Kırmızı kesikli dikey çizgi
                ax.axvline(x=x_pos, color="#E74C3C", linestyle="--",
                           linewidth=1.5, alpha=0.6, zorder=3)

                # Üste tekrar tipi etiketi (küçük)
                type_emoji = {
                    "SSR": "🔴", "Minisatellite": "🟠", "LCR": "🟣",
                    "Interspersed": "🔵", "Inverted": "🟢",
                    "Palindrome": "🟡", "Dispersed": "🟤",
                    "Segmental": "🩷", "ORF": "🩵",
                }.get(c["type"], "•")

                ax.text(x_pos, n - 0.2, type_emoji,
                        fontsize=10, ha="center", va="bottom",
                        zorder=4)

        # Y ekseni etiketleri
        ax.set_yticks(range(n))
        ax.set_yticklabels([d["name"][:30] for d in reversed(datasets)],
                           color="#E6EDF3", fontsize=9)

        # X ekseni
        ax.set_xlim(0, max_len * 1.02)
        ax.set_ylim(-0.5, n + 0.3)
        ax.set_xlabel("Pozisyon (bp)", color="#7D8590", fontsize=10)

        # Format X ekseni (kb/Mb)
        from matplotlib.ticker import FuncFormatter
        def fmt(x, _):
            if x >= 1_000_000:
                return f"{x/1_000_000:.1f}M"
            elif x >= 1_000:
                return f"{x/1_000:.0f}k"
            return f"{x:.0f}"
        ax.xaxis.set_major_formatter(FuncFormatter(fmt))

        # Stil
        ax.tick_params(colors="#7D8590", labelsize=8)
        for spine in ax.spines.values():
            spine.set_color("#30363D")
        ax.grid(True, axis="x", alpha=0.15, linestyle="--", zorder=0)

        # Başlık
        title_str = f"📍 Yan Yana Karşılaştırma — {n} dizi"
        if conserved:
            fc = sum(1 for c in conserved if c["n_datasets"] == n)
            if fc > 0:
                title_str += f"  •  {fc} korunmuş bölge (kırmızı çizgi)"
        ax.set_title(title_str, color="#E6EDF3", fontsize=12, pad=10)

        # Legend
        legend_items = [
            Patch(color="#E74C3C", label="SSR"),
            Patch(color="#F39C12", label="Mini"),
            Patch(color="#9B59B6", label="LCR"),
            Patch(color="#3498DB", label="Motif"),
            Patch(color="#2ECC71", label="Inverted"),
            Patch(color="#F1C40F", label="Palindrome"),
            Patch(color="#00D9FF", label="ORF"),
        ]
        ax.legend(handles=legend_items, loc="upper right",
                  fontsize=8, ncol=4, framealpha=0.9,
                  facecolor="#161B22", edgecolor="#30363D",
                  labelcolor="#E6EDF3")

        self._cmp_track_fig.tight_layout()
        self._cmp_track_canvas.draw()

    # ── ALT SEKME 3: ÇOKLU HİZALAMA (MSA) ───────────────────────────────

    def _build_cmp_msa_tab(self, parent):
        wrap = ctk.CTkFrame(parent, fg_color=DARK_BG)
        wrap.grid(row=0, column=0, sticky="nsew", padx=4, pady=4)
        wrap.grid_rowconfigure(0, weight=2)  # Grafik
        wrap.grid_rowconfigure(1, weight=1)  # Yorum
        wrap.grid_columnconfigure(0, weight=1)

        # Grafik
        chart_frame = ctk.CTkFrame(wrap, fg_color=DARK_BG)
        chart_frame.grid(row=0, column=0, sticky="nsew", pady=(0, 6))
        chart_frame.grid_rowconfigure(0, weight=1)
        chart_frame.grid_columnconfigure(0, weight=1)

        fig, ax = plt.subplots(figsize=(12, 5))
        fig.patch.set_facecolor(DARK_BG)
        ax.set_facecolor(PANEL_BG)
        canvas = FigureCanvasTkAgg(fig, master=chart_frame)
        canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        self._cmp_msa_fig = fig
        self._cmp_msa_ax = ax
        self._cmp_msa_canvas = canvas
        self._empty_ax(ax, canvas,
                        "MSA görünümü için ▶ KARŞILAŞTIR'a basın\n"
                        "(İlk 300 baz hizalanır)")

        # Yorum paneli
        interp_frame = ctk.CTkFrame(wrap, fg_color=PANEL_BG, corner_radius=8,
                                     border_color="#00D9FF", border_width=1)
        interp_frame.grid(row=1, column=0, sticky="nsew")

        ctk.CTkLabel(
            interp_frame,
            text="🔍  MSA Yorumu",
            font=ctk.CTkFont(size=12, weight="bold"),
            text_color="#00D9FF",
        ).pack(anchor="w", padx=10, pady=(8, 2))

        self._cmp_msa_interp = ctk.CTkTextbox(
            interp_frame,
            fg_color=DARK_BG,
            font=("Consolas", 10),
            text_color=TEXT_PRI,
            wrap="word",
            border_color=BORDER, border_width=1,
        )
        self._cmp_msa_interp.pack(fill="both", expand=True,
                                   padx=10, pady=(0, 10))
        self._cmp_msa_interp.insert(
            "1.0",
            "💡 MSA çalıştırıldığında çıkacak analizler:\n"
            "  • Korunmuşluk skoru analizi\n"
            "  • SNP ve Ti/Tv oranı\n"
            "  • Kodon seviyesi (sinonim / non-sinonim)\n"
            "  • Biyolojik anlam"
        )
        self._cmp_msa_interp.configure(state="disabled")

    def _cmp_draw_msa(self, msa: dict):
        """MSA görünümünü çiz: dizi + conservation skoru + renkli vurgu."""
        ax = self._cmp_msa_ax
        ax.clear()
        ax.set_facecolor("#0D1117")
        self._cmp_msa_fig.patch.set_facecolor(DARK_BG)

        names = msa["names"]
        aligned = msa["aligned"]
        conservation = msa["conservation"]
        consensus = msa["consensus"]
        length = msa["length"]
        truncated = msa.get("truncated", False)

        if not aligned:
            self._empty_ax(ax, self._cmp_msa_canvas, "Veri yok")
            return

        # Baz renkleri
        base_colors = {
            "A": "#E74C3C",  # kırmızı
            "T": "#3498DB",  # mavi
            "G": "#2ECC71",  # yeşil
            "C": "#F39C12",  # turuncu
            "N": "#7D8590",  # gri
            "-": "#21262D",  # boş
        }

        n = len(aligned)

        # ═══════ KORUNMUŞ KOLONLARA YEŞİL ARKAPLAN ═══════
        # ═══════ MİSMATCH KOLONLARA KIRMIZI VURGU ═══════
        for j in range(length):
            score = conservation[j]
            if score >= 0.99:
                # Tam korunmuş — yeşil arkaplan tüm kolon
                ax.add_patch(plt.Rectangle(
                    (j, 0), 1, n + 2.2,
                    facecolor="#2ECC71", edgecolor="none",
                    alpha=0.12, zorder=0))
            elif score < 0.5:
                # Düşük korunmuşluk — kırmızı arkaplan
                ax.add_patch(plt.Rectangle(
                    (j, 0), 1, n + 2.2,
                    facecolor="#E74C3C", edgecolor="none",
                    alpha=0.18, zorder=0))

        # Her dizi için bir satır (asıl renkli kareler)
        for i, (name, seq) in enumerate(zip(names, aligned)):
            y = n - i + 1  # En üstte 1. dizi
            for j, base in enumerate(seq):
                color = base_colors.get(base.upper(), "#888")
                ax.add_patch(plt.Rectangle((j, y - 0.4), 1, 0.8,
                                           facecolor=color, edgecolor="none",
                                           alpha=0.85, zorder=2))

        # Consensus satırı (kalın çerçeveli)
        y_cons = 0.5
        for j, base in enumerate(consensus):
            color = base_colors.get(base.upper(), "#7D8590")
            ax.add_patch(plt.Rectangle((j, y_cons - 0.3), 1, 0.6,
                                       facecolor=color, edgecolor="white",
                                       linewidth=0.3, alpha=0.95, zorder=2))

        # Conservation skoru çubuğu (alta) — gradient renkli
        y_cons_bar = -0.5
        for j, score in enumerate(conservation):
            if score >= 0.99:
                color = "#2ECC71"  # tam yeşil
            elif score >= 0.85:
                color = "#A3E76C"  # açık yeşil
            elif score >= 0.65:
                color = "#F1C40F"  # sarı
            elif score >= 0.45:
                color = "#F39C12"  # turuncu
            else:
                color = "#E74C3C"  # kırmızı
            height = score * 0.8
            ax.add_patch(plt.Rectangle((j, y_cons_bar), 1, height,
                                       facecolor=color, edgecolor="none",
                                       alpha=0.92, zorder=2))

        # Y ekseni etiketleri
        y_ticks = list(range(2, n + 2)) + [y_cons, y_cons_bar + 0.4]
        y_labels = [name[:25] for name in reversed(names)] + \
                    ["Consensus", "Conservation"]
        ax.set_yticks(y_ticks)
        ax.set_yticklabels(y_labels, color="#E6EDF3", fontsize=9)

        # X ekseni
        ax.set_xlim(0, length)
        ax.set_ylim(-0.8, n + 1.7)
        ax.set_xlabel("Pozisyon (bp)", color="#7D8590", fontsize=10)

        # Stil
        ax.tick_params(colors="#7D8590", labelsize=8)
        for spine in ax.spines.values():
            spine.set_color("#30363D")
        ax.grid(False)

        # Başlık + istatistikler
        avg_score = sum(conservation) / len(conservation) if conservation else 0
        full_cons = sum(1 for c in conservation if c >= 0.99)
        title = (f"🧬 MSA — {n} dizi, {length} bp  •  "
                 f"Korunmuş %{avg_score*100:.0f}  •  "
                 f"{full_cons} tam korunmuş kolon (yeşil)")
        if truncated:
            title += "  (İlk 300 bp)"
        ax.set_title(title, color="#E6EDF3", fontsize=11, pad=10)

        # Legend (genişletilmiş)
        legend_items = [
            Patch(color="#E74C3C", label="A"),
            Patch(color="#3498DB", label="T"),
            Patch(color="#2ECC71", label="G"),
            Patch(color="#F39C12", label="C"),
            Patch(facecolor="#2ECC71", alpha=0.3, label="Korunmuş"),
            Patch(facecolor="#E74C3C", alpha=0.3, label="Mismatch"),
        ]
        ax.legend(handles=legend_items, loc="upper right",
                  fontsize=8, ncol=6, framealpha=0.9,
                  facecolor="#161B22", edgecolor="#30363D",
                  labelcolor="#E6EDF3")

        self._cmp_msa_fig.tight_layout()
        self._cmp_msa_canvas.draw()

    def _build_help_tab(self, parent):
        """Sol: konu listesi, Sağ: detay metni — kapsamlı rehber."""
        # Sol panel: konu kategorileri
        left = ctk.CTkFrame(parent, fg_color=PANEL_BG, corner_radius=8,
                            width=290)
        left.grid(row=0, column=0, sticky="nsew", padx=(8, 4), pady=8)
        left.grid_propagate(False)
        left.grid_rowconfigure(2, weight=1)

        ctk.CTkLabel(
            left, text="📚  Konular",
            font=ctk.CTkFont(size=14, weight="bold"),
            text_color=TEXT_PRI
        ).grid(row=0, column=0, sticky="w", padx=12, pady=(12, 2))

        ctk.CTkLabel(
            left,
            text="Aşağıdan bir konu seçin ve\nsağ tarafta açıklamasını okuyun.",
            font=ctk.CTkFont(size=10), text_color=TEXT_SEC,
            justify="left",
        ).grid(row=1, column=0, sticky="w", padx=12, pady=(0, 4))

        topic_scroll = ctk.CTkScrollableFrame(
            left, fg_color="transparent",
            scrollbar_button_color=BORDER)
        topic_scroll.grid(row=2, column=0, sticky="nsew", padx=6, pady=4)

        # Konuları kategorilere ayır
        categories = {}
        for key, topic in TOPICS.items():
            cat = topic["category"]
            if cat not in categories:
                categories[cat] = []
            categories[cat].append((key, topic))

        # Kategoriye göre buton oluştur
        for cat in ["🚀 Başlangıç", "🧬 Tekrar Türleri", "🩵 Protein Analizi",
                    "📊 İstatistikler", "📈 Görselleştirme", "💡 İpuçları"]:
            if cat not in categories:
                continue
            ctk.CTkLabel(
                topic_scroll, text=cat,
                font=ctk.CTkFont(size=11, weight="bold"),
                text_color="#58A6FF", anchor="w",
            ).pack(anchor="w", padx=4, pady=(8, 2), fill="x")

            for key, topic in categories[cat]:
                btn = ctk.CTkButton(
                    topic_scroll,
                    text=f"  {topic['icon']}  {topic['title']}",
                    anchor="w", height=32,
                    font=ctk.CTkFont(size=10),
                    fg_color=CARD_BG, hover_color="#1F6FEB",
                    text_color=TEXT_PRI, corner_radius=4,
                    command=lambda k=key: self._show_topic(k),
                )
                btn.pack(fill="x", padx=4, pady=1)

        # Sağ panel: detay metni
        right = ctk.CTkFrame(parent, fg_color=PANEL_BG, corner_radius=8)
        right.grid(row=0, column=1, sticky="nsew", padx=(4, 8), pady=8)
        right.grid_rowconfigure(0, weight=1)
        right.grid_columnconfigure(0, weight=1)

        self._help_text = ctk.CTkTextbox(
            right, fg_color=CARD_BG,
            font=("Segoe UI", 11), text_color=TEXT_PRI,
            wrap="word", border_color=BORDER, border_width=1,
            corner_radius=6,
        )
        self._help_text.grid(row=0, column=0, sticky="nsew",
                             padx=10, pady=10)

        # İlk açılışta hoşgeldin
        self._show_topic("kategori_baslama")

        parent.grid_columnconfigure(1, weight=1)

    def _show_topic(self, topic_key: str):
        """Yardım sekmesinde bir konuyu göster."""
        topic = TOPICS.get(topic_key)
        if not topic:
            return

        content = f"{topic['icon']} {topic['title']}\n"
        content += "═" * 60 + "\n\n"
        content += topic["content"].strip()

        self._help_text.configure(state="normal")
        self._help_text.delete("1.0", "end")
        self._help_text.insert("1.0", content)
        self._help_text.configure(state="disabled")

    # ========================================================================
    # DOSYA YÜKLEME
    # ========================================================================

    def _load_fasta(self):
        path = filedialog.askopenfilename(
            title="FASTA Dosyası Seç",
            filetypes=[("FASTA", "*.fa *.fasta *.fna *.ffn *.faa *.frn"),
                       ("Tüm dosyalar", "*.*")])
        if not path:
            return
        self.fasta_path = path
        try:
            stats = self.controller.load_sequence(path)
            self.lbl_fasta.configure(
                text=f"✓  {os.path.basename(path)}", text_color="#3FB950")
            self._stat_widgets["seq_len"].configure(text=f"{stats['length']:,}")
            self._stat_widgets["gc_content"].configure(text=f"%{stats['gc_content']}")
        except Exception as exc:
            messagebox.showerror("FASTA Hatası", str(exc))

    def _load_motifs(self):
        path = filedialog.askopenfilename(
            title="Motif Listesi Seç",
            filetypes=[("JSON / CSV", "*.json *.csv"), ("Tüm dosyalar", "*.*")])
        if not path:
            return
        self.motif_path = path
        try:
            motifs = self.controller.load_motifs(path)
            cats = self.controller.get_motif_categories()
            self.lbl_motif.configure(
                text=f"✓  {os.path.basename(path)}\n"
                     f"({len(motifs)} motif, {len(cats)} kategori)",
                text_color="#3FB950")
            self._populate_category_list()
        except Exception as exc:
            messagebox.showerror("Motif Hatası", str(exc))

    # ========================================================================
    # ANALİZ
    # ========================================================================

    def _get_params(self) -> dict:
        def flt(w, d):
            try:   return float(w.get())
            except: return d
        def nt(w, d):
            try:   return int(w.get())
            except: return d

        if self._category_vars:
            allowed_cats = self._get_selected_categories()
        else:
            allowed_cats = "all"

        return {
            "find_ssr":               self.var_ssr.get(),
            "ssr_min_unit":           nt(self.e_ssr_min,    1),
            "ssr_max_unit":           nt(self.e_ssr_max,    3),
            "ssr_min_copies":         nt(self.e_ssr_copy,   3),
            "find_minisatellite":     self.var_mini.get(),
            "mini_min_unit":          nt(self.e_min_min,   10),
            "mini_max_unit":          nt(self.e_min_max,   20),
            "mini_min_copies":        2,
            "find_lcr":               self.var_lcr.get(),
            "lcr_window":             nt(self.e_lcr_win,   50),
            "lcr_step":               10,
            "entropy_threshold":      flt(self.e_entropy,   1.5),
            "find_inverted":          self.var_inv.get(),
            "inv_min_arm":            nt(self.e_inv_min,    6),
            "inv_max_arm":            nt(self.e_inv_max,   30),
            "inv_max_spacer":         nt(self.e_inv_spc,   15),
            "find_palindrome":        self.var_pal.get(),
            "find_restriction_sites": self.var_re.get(),
            "pal_min_len":            nt(self.e_pal_min,    4),
            "pal_max_len":            nt(self.e_pal_max,   20),
            "pal_max_spc":            nt(self.e_pal_spc,    8),
            "find_dispersed":         self.var_disp.get(),
            "disp_kmer":              nt(self.e_disp_kmer,  12),
            "disp_identity":          flt(self.e_disp_ident, 80.0) / 100.0,
            "disp_min_len":           nt(self.e_disp_len,   50),
            "disp_min_dist":          nt(self.e_disp_dist, 500),
            "disp_step":              5,
            "disp_max_ext":           200,
            "find_segmental":         self.var_seg.get(),
            "seg_kmer":               nt(self.e_seg_kmer,    20),
            "seg_identity":           flt(self.e_seg_ident,  90.0) / 100.0,
            "seg_min_len":            nt(self.e_seg_len,   1000),
            "seg_min_dist":           nt(self.e_seg_dist, 10000),
            "seg_chain_gap":          500,
            "seg_step":               20,
            "find_interspersed":      self.var_inter.get(),
            "allowed_motif_categories": allowed_cats,
            # ── ADIM 6: ORF parametreleri ──
            "find_orf":               self.var_orf.get(),
            "orf_min_aa":             nt(self.e_orf_min, 50),
            "orf_require_start":      self.var_orf_atg.get(),
            "orf_both_strands":       self.var_orf_both.get(),
            # Genel
            "mismatch_threshold":     flt(self.e_mismatch,  10.0) / 100.0,
            "p_threshold":            flt(self.e_pthresh,   0.05),
        }

    def _run_analysis(self):
        if not self.fasta_path:
            messagebox.showwarning("Uyarı", "Lütfen önce bir FASTA dosyası yükleyin!")
            return
        self.btn_run.configure(state="disabled", text="⏳  Analiz ediliyor…")
        self.pb.set(0)
        params = self._get_params()

        def worker():
            try:
                results = self.controller.run_analysis(params)
                self.after(0, self._on_done, results)
            except Exception as exc:
                self.after(0, self._on_err, str(exc))

        threading.Thread(target=worker, daemon=True).start()

    def _on_done(self, results: List[RepeatRecord]):
        self.btn_run.configure(state="normal", text="▶   ANALİZİ BAŞLAT")
        self.btn_export.configure(state="normal")
        self.btn_export_pdf.configure(state="normal")
        if self.controller.orf_results:
            self.btn_export_prot.configure(state="normal")

        summary = self.controller.get_summary()
        by_type = summary["by_type"]
        orf_sum = summary.get("orf_summary", {})

        self._stat_widgets["total_repeats"].configure(text=str(summary["total_repeats"]))
        self._stat_widgets["orf_count"].configure(text=str(orf_sum.get("count", 0)))
        self._stat_widgets["inter_count"].configure(text=str(by_type.get("Interspersed", 0)))
        self._stat_widgets["disp_count"].configure(text=str(by_type.get("Dispersed", 0)))
        avg_pi = orf_sum.get("avg_pI", 0)
        self._stat_widgets["avg_pi"].configure(
            text=f"{avg_pi:.2f}" if avg_pi else "—")
        self._stat_widgets["coverage"].configure(text=f"%{summary['coverage_percent']}")

        self._populate_table(results)
        self._draw_track(results)
        self._draw_entropy()
        self._draw_pie(summary)
        self._draw_category_breakdown(summary)
        self._populate_orf_listbox()

        # Toplam aa kompozisyonunu varsayılan olarak göster
        if orf_sum.get("aa_composition"):
            self._draw_aa_composition(
                orf_sum["aa_composition"],
                title=f"Toplam Aminoasit Kompozisyonu ({orf_sum['count']} ORF)")

        # İlk ORF'yi otomatik seç
        if self.controller.orf_results:
            self._show_orf_details(0)

        self.tabs.set("🩵  Protein Analizi")

    def _on_err(self, msg: str):
        self.btn_run.configure(state="normal", text="▶   ANALİZİ BAŞLAT")
        messagebox.showerror("Analiz Hatası", msg)

    def _cb_progress(self, msg: str, pct: float):
        self.after(0, self.pb.set, pct / 100)
        self.after(0, self.lbl_progress.configure, {"text": msg})

    # ========================================================================
    # TABLO
    # ========================================================================

    def _populate_table(self, results: List[RepeatRecord]):
        self._all_rows = []
        for r in results:
            d = r.to_dict()
            vals = (
                d["type"], d["start"], d["end"], d["length"],
                d.get("frame")          if d.get("frame")          is not None else "—",
                d.get("strand")         or "—",
                d.get("protein_length") if d.get("protein_length") is not None else "—",
                f"{d['mol_weight']:,.0f}" if d.get("mol_weight")    is not None else "—",
                f"{d['pI']:.2f}"        if d.get("pI")             is not None else "—",
                d.get("motif_name") or "—",
            )
            self._all_rows.append((vals, d["type"]))
        self._apply_filter()

    def _apply_filter(self, *_):
        self.tree.delete(*self.tree.get_children())
        ft   = self.filter_var.get()
        srch = self.search_var.get().lower()
        shown = 0

        # Türlere göre sayım (özet kartları için)
        type_counts = {key: 0 for key in self._summary_cards.keys()}

        for i, (vals, rtype) in enumerate(self._all_rows):
            # Tür sayımına ekle (filtreden bağımsız — her zaman tüm sayıları göster)
            if rtype in type_counts:
                type_counts[rtype] += 1

            if ft != "Tümü" and rtype != ft:
                continue
            if srch and not any(srch in str(v).lower() for v in vals):
                continue
            tags = [rtype.replace(" ", "")]
            if i % 2 == 0:
                tags.append("even")
            self.tree.insert("", "end", values=vals, tags=tags)
            shown += 1

        self._rc_var.set(f"{shown} kayıt gösteriliyor")

        # Özet kartlarını güncelle
        for key, count in type_counts.items():
            if key in self._summary_cards:
                self._summary_cards[key].configure(text=str(count))

    def _sort_tree(self, col):
        items = [(self.tree.set(k, col), k) for k in self.tree.get_children("")]
        try:
            items.sort(key=lambda t: float(t[0].replace("%", "").replace(",", "")))
        except:
            items.sort()
        for idx, (_, k) in enumerate(items):
            self.tree.move(k, "", idx)

    # ========================================================================
    # GRAFİKLER
    # ========================================================================

    def _draw_track(self, results: List[RepeatRecord]):
        ax = self._track_ax
        ax.clear()
        ax.set_facecolor("#0D1117")
        self._track_fig.patch.set_facecolor(DARK_BG)
        seq_len = self.controller.seq_stats.get("length", 1)
        seq_id  = self.controller.seq_stats.get("id", "")
        y_levels = {RepeatType.SSR: 8, RepeatType.MINISATELLITE: 7,
                    RepeatType.LCR: 6, RepeatType.INTERSPERSED: 5,
                    RepeatType.INVERTED: 4, RepeatType.PALINDROME: 3,
                    RepeatType.DISPERSED: 2, RepeatType.SEGMENTAL: 1,
                    RepeatType.ORF: 0}
        y_labels = {8: "SSR", 7: "Minisatellit", 6: "LCR", 5: "Interspersed",
                    4: "Inverted", 3: "Palindrome", 2: "Dispersed",
                    1: "Segmental", 0: "ORF"}
        y_colors = {8: "#E74C3C", 7: "#F39C12", 6: "#9B59B6", 5: "#3498DB",
                    4: "#2ECC71", 3: "#F1C40F", 2: "#E67E22", 1: "#FF6B9D",
                    0: "#00D9FF"}

        for y in range(9):
            ax.barh(y, seq_len, height=0.55, color=y_colors[y], alpha=0.07,
                    edgecolor=y_colors[y], linewidth=0.5)

        min_width = max(seq_len * 0.001, 1)
        for rep in results:
            y     = y_levels.get(rep.repeat_type, 0)
            color = REPEAT_COLORS.get(rep.repeat_type, "#888")
            w     = max(rep.length, min_width)
            ax.add_patch(Rectangle(
                (rep.start_pos, y - 0.26), w, 0.52,
                facecolor=color, alpha=0.82, edgecolor="none"))
            if (rep.repeat_type in (RepeatType.DISPERSED, RepeatType.SEGMENTAL)
                    and rep.partner_start is not None):
                pw = max(rep.partner_end - rep.partner_start, min_width)
                ax.add_patch(Rectangle(
                    (rep.partner_start, y - 0.26), pw, 0.52,
                    facecolor=color, alpha=0.45, edgecolor=color,
                    linewidth=0.8, linestyle="--"))

        ax.set_xlim(0, seq_len)
        ax.set_ylim(-0.6, 8.7)

        def fmt_bp(x, _):
            if x >= 1_000_000: return f"{x/1e6:.1f}M"
            if x >= 1_000:     return f"{x/1e3:.0f}k"
            return str(int(x))

        ax.xaxis.set_major_formatter(mticker.FuncFormatter(fmt_bp))
        ax.set_yticks(list(y_labels.keys()))
        ax.set_yticklabels(list(y_labels.values()), color=TEXT_SEC, fontsize=8)
        ax.set_xlabel("Genomik Pozisyon (bp)", color=TEXT_SEC, fontsize=11)
        ax.set_title(f"Track View — {seq_id}  ({seq_len:,} bp)",
                     color=TEXT_PRI, fontsize=12, fontweight="bold", pad=12)
        ax.tick_params(colors=TEXT_SEC)
        for sp in ax.spines.values():
            sp.set_color(BORDER)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(handles=[Patch(facecolor=REPEAT_COLORS[t], label=t.value)
                           for t in RepeatType],
                  loc="upper right", facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, fontsize=8)
        self._track_fig.tight_layout()
        self.track_canvas.draw()

    def _draw_entropy(self):
        pos, ent = self.controller.get_entropy_profile(window_size=50, step=10)
        if len(pos) == 0:
            return
        ax = self._ent_ax
        ax.clear()
        ax.set_facecolor(PANEL_BG)
        self._ent_fig.patch.set_facecolor(DARK_BG)
        threshold = self.controller.engine.entropy_threshold
        ax.fill_between(pos, ent, 0, alpha=0.2, color="#3498DB")
        ax.plot(pos, ent, color="#3498DB", linewidth=0.9, label="Shannon H")
        ax.axhline(threshold, color="#E74C3C", linestyle="--",
                   linewidth=1.4, label=f"LCR Eşiği H={threshold}")
        ax.fill_between(pos, ent, threshold, where=(ent < threshold),
                        color="#E74C3C", alpha=0.28, label="LCR")
        ax.set_ylim(0, 2.15)
        ax.set_xlabel("Pozisyon (bp)", color=TEXT_SEC, fontsize=11)
        ax.set_ylabel("Shannon H", color=TEXT_SEC, fontsize=11)
        ax.set_title("Shannon Entropi Profili", color=TEXT_PRI,
                     fontsize=12, fontweight="bold")
        ax.tick_params(colors=TEXT_SEC)
        for sp in ax.spines.values():
            sp.set_color(BORDER)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, fontsize=9)
        self._ent_fig.tight_layout()
        self.ent_canvas.draw()

    def _draw_pie(self, summary: dict):
        by_type = summary.get("by_type", {})
        if not by_type:
            return
        ax = self._pie_ax
        ax.clear()
        self._pie_fig.patch.set_facecolor(DARK_BG)
        ax.set_facecolor(DARK_BG)
        labels = list(by_type.keys())
        sizes  = list(by_type.values())
        color_map = {"SSR": "#E74C3C", "Minisatellite": "#F39C12",
                     "LCR": "#9B59B6", "Interspersed": "#3498DB",
                     "Inverted": "#2ECC71", "Palindrome": "#F1C40F",
                     "Dispersed": "#E67E22", "Segmental": "#FF6B9D",
                     "ORF": "#00D9FF"}
        colors = [color_map.get(l, "#888") for l in labels]
        wedges, texts, autotexts = ax.pie(
            sizes, labels=labels, colors=colors,
            autopct="%1.1f%%", startangle=140, pctdistance=0.78,
            wedgeprops=dict(width=0.55, edgecolor=DARK_BG, linewidth=2))
        for t in texts:
            t.set_color(TEXT_PRI); t.set_fontsize(10)
        for at in autotexts:
            at.set_color(DARK_BG); at.set_fontweight("bold"); at.set_fontsize(9)
        ax.set_title(f"Tür Dağılımı (toplam: {sum(sizes)})",
                     color=TEXT_PRI, fontsize=12, fontweight="bold", pad=16)
        self._pie_fig.tight_layout()
        self.pie_canvas.draw()

    def _draw_category_breakdown(self, summary: dict):
        by_cat = summary.get("by_category", {})
        ax = self._cat_ax
        ax.clear()
        ax.set_facecolor(PANEL_BG)
        self._cat_fig.patch.set_facecolor(DARK_BG)
        if not by_cat:
            self._empty_ax(ax, self._cat_canvas,
                           "Hiç motif eşleşmesi yok")
            return
        sorted_cats = sorted(by_cat.items(), key=lambda x: x[1], reverse=True)
        labels = [c[0] for c in sorted_cats]
        sizes  = [c[1] for c in sorted_cats]
        colors = [CATEGORY_COLORS.get(c, "#888") for c in labels]
        bars = ax.barh(labels, sizes, color=colors, edgecolor="none", alpha=0.9)
        for bar, size in zip(bars, sizes):
            ax.text(bar.get_width() + max(sizes) * 0.01,
                    bar.get_y() + bar.get_height() / 2,
                    str(size), va="center", color=TEXT_PRI,
                    fontsize=10, fontweight="bold")
        ax.set_xlabel("Eşleşme Sayısı", color=TEXT_SEC, fontsize=11)
        ax.set_title(f"Motif Kategorisi Dağılımı (toplam: {sum(sizes)})",
                     color=TEXT_PRI, fontsize=12, fontweight="bold", pad=12)
        ax.tick_params(colors=TEXT_SEC)
        for sp in ax.spines.values():
            sp.set_color(BORDER)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.invert_yaxis()
        self._cat_fig.tight_layout()
        self._cat_canvas.draw()

    # ========================================================================
    # DIŞA AKTARMA
    # ========================================================================

    def _export_results(self):
        path = filedialog.asksaveasfilename(
            title="Sonuçları Kaydet", defaultextension=".csv",
            filetypes=[("CSV", "*.csv"), ("Tüm dosyalar", "*.*")])
        if not path:
            return
        try:
            self.controller.export_results(path)
            messagebox.showinfo("Başarılı", f"Kaydedildi:\n{path}")
        except Exception as exc:
            messagebox.showerror("Hata", str(exc))

    def _export_proteins(self):
        path = filedialog.asksaveasfilename(
            title="Protein FASTA Kaydet", defaultextension=".fasta",
            filetypes=[("FASTA", "*.fasta *.fa"), ("Tüm dosyalar", "*.*")])
        if not path:
            return
        try:
            self.controller.export_proteins_fasta(path)
            n = len(self.controller.orf_results)
            messagebox.showinfo("Başarılı",
                                f"{n} protein dizisi kaydedildi:\n{path}")
        except Exception as exc:
            messagebox.showerror("Hata", str(exc))

    def _export_pdf(self):
        """Profesyonel PDF rapor üretimi (Adım 7)."""
        path = filedialog.asksaveasfilename(
            title="PDF Raporu Kaydet",
            defaultextension=".pdf",
            initialfile=f"genomik_rapor_{self.controller.seq_stats.get('id', 'analiz')}.pdf",
            filetypes=[("PDF Dosyası", "*.pdf"), ("Tüm dosyalar", "*.*")])
        if not path:
            return

        # Yükleniyor göstergesi
        self.btn_export_pdf.configure(state="disabled",
                                      text="⏳  PDF oluşturuluyor...")
        self.update()

        def worker():
            try:
                self.controller.export_pdf_report(path)
                self.after(0, self._on_pdf_done, path)
            except Exception as exc:
                self.after(0, self._on_pdf_err, str(exc))

        threading.Thread(target=worker, daemon=True).start()

    def _on_pdf_done(self, path: str):
        self.btn_export_pdf.configure(state="normal",
                                      text="📄  PDF RAPOR OLUŞTUR")

        # PDF'yi açıp açmayacağını sor
        result = messagebox.askyesno(
            "PDF Oluşturuldu! ✓",
            f"Profesyonel rapor başarıyla kaydedildi:\n\n{path}\n\n"
            "Şimdi açmak ister misiniz?")
        if result:
            try:
                os.startfile(path)   # Windows
            except AttributeError:
                import subprocess, sys
                opener = "open" if sys.platform == "darwin" else "xdg-open"
                subprocess.call([opener, path])

    def _on_pdf_err(self, msg: str):
        self.btn_export_pdf.configure(state="normal",
                                      text="📄  PDF RAPOR OLUŞTUR")
        if "reportlab" in msg.lower() or "no module" in msg.lower():
            messagebox.showerror(
                "Eksik Kütüphane",
                "PDF üretimi için 'reportlab' ve 'Pillow' kütüphaneleri gerekli.\n\n"
                "Terminal/PowerShell'de şunu çalıştırın:\n\n"
                "pip install reportlab Pillow")
        else:
            messagebox.showerror("PDF Hatası", msg)

    def _configure_treeview_style(self):
        style = ttk.Style(self)
        style.theme_use("clam")
        style.configure("Dark.Treeview",
                        background=PANEL_BG, foreground=TEXT_PRI,
                        rowheight=27, fieldbackground=PANEL_BG,
                        borderwidth=0, font=("Consolas", 10))
        style.configure("Dark.Treeview.Heading",
                        background=CARD_BG, foreground=TEXT_SEC,
                        relief="flat", font=("Arial", 10, "bold"))
        style.map("Dark.Treeview",
                  background=[("selected", "#1F6FEB")],
                  foreground=[("selected", "#FFFFFF")])
