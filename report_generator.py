"""
report_generator.py
ReportLab kullanarak profesyonel PDF analiz raporu üretir.

İçerik:
  • Kapak sayfası
  • Yönetici özeti (otomatik yorumlanmış)
  • Dizi istatistikleri
  • Track view ve dağılım grafikleri (Matplotlib → PNG → PDF)
  • Tekrar türleri detayı
  • ORF / protein bulguları
  • Motif kategorisi dağılımı
  • Sonuç ve otomatik biyolojik yorumlar
"""
from __future__ import annotations

import io
import os
from datetime import datetime
from typing import List, Dict, Optional

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
import matplotlib.ticker as mticker
import numpy as np

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import cm, mm
from reportlab.lib.enums import TA_CENTER, TA_LEFT, TA_JUSTIFY
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Image, PageBreak,
    Table, TableStyle, KeepTogether
)
from reportlab.pdfgen import canvas as canvas_mod

from repeat_objects import RepeatRecord, RepeatType


# ── PDF renk şeması (RGB 0-1) ───────────────────────────────────────────────
PDF_COLORS = {
    "primary":      colors.HexColor("#1A2332"),
    "accent":       colors.HexColor("#1F6FEB"),
    "success":      colors.HexColor("#238636"),
    "danger":       colors.HexColor("#E74C3C"),
    "text_pri":     colors.HexColor("#1A2332"),
    "text_sec":     colors.HexColor("#6B7280"),
    "border":       colors.HexColor("#D0D7DE"),
    "bg_light":     colors.HexColor("#F6F8FA"),

    "ssr":          colors.HexColor("#E74C3C"),
    "minisat":      colors.HexColor("#F39C12"),
    "lcr":          colors.HexColor("#9B59B6"),
    "interspersed": colors.HexColor("#3498DB"),
    "inverted":     colors.HexColor("#2ECC71"),
    "palindrome":   colors.HexColor("#F1C40F"),
    "dispersed":    colors.HexColor("#E67E22"),
    "segmental":    colors.HexColor("#FF6B9D"),
    "orf":          colors.HexColor("#00A8C9"),
}


REPEAT_HEX = {
    RepeatType.SSR:           "#E74C3C",
    RepeatType.MINISATELLITE: "#F39C12",
    RepeatType.LCR:           "#9B59B6",
    RepeatType.INTERSPERSED:  "#3498DB",
    RepeatType.INVERTED:      "#2ECC71",
    RepeatType.PALINDROME:    "#F1C40F",
    RepeatType.DISPERSED:     "#E67E22",
    RepeatType.SEGMENTAL:     "#FF6B9D",
    RepeatType.ORF:           "#00A8C9",
}


class ReportGenerator:
    """Genomik analiz sonuçlarından profesyonel PDF rapor üretir."""

    def __init__(self, results, summary, seq_stats, orf_results=None,
                 entropy_data=None, motifs_count=0):
        self.results       = results
        self.summary       = summary
        self.seq_stats     = seq_stats
        self.orf_results   = orf_results or []
        self.entropy_data  = entropy_data    # (positions, entropies)
        self.motifs_count  = motifs_count
        self.styles        = self._init_styles()

    def _init_styles(self):
        """Profesyonel stil tanımları."""
        styles = getSampleStyleSheet()

        styles.add(ParagraphStyle(
            name="CoverTitle",
            parent=styles["Title"],
            fontSize=28,
            textColor=PDF_COLORS["primary"],
            alignment=TA_CENTER,
            spaceAfter=10,
            leading=34,
        ))
        styles.add(ParagraphStyle(
            name="CoverSubtitle",
            fontSize=14,
            textColor=PDF_COLORS["text_sec"],
            alignment=TA_CENTER,
            spaceAfter=20,
        ))
        styles.add(ParagraphStyle(
            name="SectionTitle",
            parent=styles["Heading1"],
            fontSize=16,
            textColor=PDF_COLORS["primary"],
            spaceAfter=12,
            spaceBefore=14,
            borderPadding=4,
        ))
        styles.add(ParagraphStyle(
            name="SubSection",
            parent=styles["Heading2"],
            fontSize=12,
            textColor=PDF_COLORS["accent"],
            spaceAfter=8,
            spaceBefore=10,
        ))
        styles.add(ParagraphStyle(
            name="BodyTR",
            fontSize=10,
            textColor=PDF_COLORS["text_pri"],
            alignment=TA_JUSTIFY,
            spaceAfter=6,
            leading=14,
        ))
        styles.add(ParagraphStyle(
            name="Caption",
            fontSize=9,
            textColor=PDF_COLORS["text_sec"],
            alignment=TA_CENTER,
            spaceAfter=10,
            italic=True,
        ))
        styles.add(ParagraphStyle(
            name="HighlightBox",
            fontSize=10,
            textColor=PDF_COLORS["text_pri"],
            backColor=PDF_COLORS["bg_light"],
            borderPadding=8,
            spaceAfter=12,
            spaceBefore=6,
            leftIndent=10,
            rightIndent=10,
        ))
        return styles

    # ==================================================================
    # ANA ÜRETİM
    # ==================================================================

    def generate(self, output_path: str):
        """PDF raporu oluşturur ve verilen yola kaydeder."""
        doc = SimpleDocTemplate(
            output_path,
            pagesize=A4,
            leftMargin=2*cm, rightMargin=2*cm,
            topMargin=2*cm, bottomMargin=2*cm,
            title="Genomik Tekrar Analiz Raporu",
            author="Genomik Tekrar Analizörü",
        )

        story = []

        # 1. Kapak
        story.extend(self._build_cover())
        story.append(PageBreak())

        # 2. Yönetici özeti
        story.extend(self._build_executive_summary())
        story.append(PageBreak())

        # 3. Dizi bilgileri
        story.extend(self._build_sequence_info())
        story.append(Spacer(1, 0.5*cm))

        # 4. Track view grafiği
        story.extend(self._build_track_section())
        story.append(PageBreak())

        # 5. Dağılım grafikleri
        story.extend(self._build_distribution_section())
        story.append(PageBreak())

        # 6. Tekrar türleri detayı
        story.extend(self._build_repeat_details())

        # 7. Motif kategorileri (varsa)
        if self.summary.get("by_category"):
            story.append(PageBreak())
            story.extend(self._build_motif_section())

        # 8. ORF / Protein bulguları (varsa)
        if self.orf_results:
            story.append(PageBreak())
            story.extend(self._build_orf_section())

        # 9. Sonuç ve yorumlar
        story.append(PageBreak())
        story.extend(self._build_conclusion())

        doc.build(story, onFirstPage=self._draw_cover_bg,
                  onLaterPages=self._draw_page_footer)

    # ==================================================================
    # SAYFA DEKORASYON
    # ==================================================================

    def _draw_cover_bg(self, canvas, doc):
        """Kapak arka plan dekorasyonu."""
        width, height = A4
        # Üst bant
        canvas.setFillColor(PDF_COLORS["primary"])
        canvas.rect(0, height - 4*cm, width, 4*cm, fill=1, stroke=0)
        # Alt bant
        canvas.setFillColor(PDF_COLORS["accent"])
        canvas.rect(0, 0, width, 1.5*cm, fill=1, stroke=0)

    def _draw_page_footer(self, canvas, doc):
        """Diğer sayfaların alt bilgisi."""
        canvas.saveState()
        width, _ = A4
        canvas.setFont("Helvetica", 8)
        canvas.setFillColor(PDF_COLORS["text_sec"])
        canvas.drawString(2*cm, 1*cm,
                          f"Genomik Tekrar Analiz Raporu  •  "
                          f"{datetime.now().strftime('%d.%m.%Y')}")
        canvas.drawRightString(width - 2*cm, 1*cm, f"Sayfa {doc.page}")
        # Üst çizgi
        canvas.setStrokeColor(PDF_COLORS["border"])
        canvas.setLineWidth(0.5)
        canvas.line(2*cm, 1.5*cm, width - 2*cm, 1.5*cm)
        canvas.restoreState()

    # ==================================================================
    # 1. KAPAK
    # ==================================================================

    def _build_cover(self) -> List:
        story = []
        story.append(Spacer(1, 4*cm))
        story.append(Paragraph("🧬", ParagraphStyle(
            name="logo", fontSize=72, alignment=TA_CENTER,
            textColor=PDF_COLORS["accent"])))
        story.append(Spacer(1, 0.5*cm))
        story.append(Paragraph("GENOMİK TEKRAR<br/>ANALİZ RAPORU",
                               self.styles["CoverTitle"]))
        story.append(Spacer(1, 0.3*cm))
        story.append(Paragraph("Bioinformatics Suite",
                               self.styles["CoverSubtitle"]))
        story.append(Spacer(1, 2*cm))

        # Bilgi tablosu
        seq_id    = self.seq_stats.get("id", "—")
        filename  = self.seq_stats.get("filepath", "—")
        seq_len   = self.seq_stats.get("length", 0)
        gc        = self.seq_stats.get("gc_content", 0)
        n_repeats = self.summary.get("total_repeats", 0)
        coverage  = self.summary.get("coverage_percent", 0)

        info_data = [
            ["Dizi Tanımlayıcı:",     seq_id],
            ["Dosya Adı:",            filename],
            ["Dizi Uzunluğu:",        f"{seq_len:,} bp"],
            ["GC İçeriği:",           f"%{gc}"],
            ["Toplam Tekrar:",        f"{n_repeats}"],
            ["Genom Kapsamı:",        f"%{coverage}"],
            ["Rapor Tarihi:",         datetime.now().strftime("%d %B %Y, %H:%M")],
        ]
        tbl = Table(info_data, colWidths=[5.5*cm, 9*cm])
        tbl.setStyle(TableStyle([
            ("FONTNAME", (0, 0), (0, -1), "Helvetica-Bold"),
            ("FONTNAME", (1, 0), (1, -1), "Helvetica"),
            ("FONTSIZE", (0, 0), (-1, -1), 10),
            ("TEXTCOLOR", (0, 0), (0, -1), PDF_COLORS["primary"]),
            ("TEXTCOLOR", (1, 0), (1, -1), PDF_COLORS["text_pri"]),
            ("ALIGN",    (0, 0), (0, -1), "RIGHT"),
            ("ALIGN",    (1, 0), (1, -1), "LEFT"),
            ("VALIGN",   (0, 0), (-1, -1), "MIDDLE"),
            ("ROWBACKGROUNDS", (0, 0), (-1, -1),
             [colors.white, PDF_COLORS["bg_light"]]),
            ("BOX",      (0, 0), (-1, -1), 0.5, PDF_COLORS["border"]),
            ("INNERGRID",(0, 0), (-1, -1), 0.3, PDF_COLORS["border"]),
            ("LEFTPADDING",  (0, 0), (-1, -1), 12),
            ("RIGHTPADDING", (0, 0), (-1, -1), 12),
            ("TOPPADDING",   (0, 0), (-1, -1), 8),
            ("BOTTOMPADDING",(0, 0), (-1, -1), 8),
        ]))
        story.append(tbl)
        return story

    # ==================================================================
    # 2. YÖNETİCİ ÖZETİ
    # ==================================================================

    def _build_executive_summary(self) -> List:
        story = []
        story.append(Paragraph("Yönetici Özeti", self.styles["SectionTitle"]))

        seq_len  = self.seq_stats.get("length", 1)
        gc       = self.seq_stats.get("gc_content", 50)
        coverage = self.summary.get("coverage_percent", 0)
        by_type  = self.summary.get("by_type", {})

        # Otomatik yorumlu özet metni
        gc_comment = self._comment_gc(gc)
        cov_comment = self._comment_coverage(coverage)

        summary_text = (
            f"Bu raporda <b>{seq_len:,} baz çifti (bp)</b> uzunluğundaki dizi "
            f"<b>%{gc} GC içeriği</b> ile analiz edilmiştir. {gc_comment} "
            f"Toplam <b>{self.summary.get('total_repeats', 0)}</b> adet tekrar "
            f"tespit edilmiş ve dizinin <b>%{coverage}</b>'sı tekrar bölgeleriyle "
            f"kaplıdır. {cov_comment}"
        )
        story.append(Paragraph(summary_text, self.styles["BodyTR"]))
        story.append(Spacer(1, 0.5*cm))

        # Anahtar metrik kartları (3x2 grid)
        cards_data = [
            [self._metric_cell("SSR / Mikrosatellit",
                               by_type.get("SSR", 0), "ssr"),
             self._metric_cell("Minisatellit",
                               by_type.get("Minisatellite", 0), "minisat"),
             self._metric_cell("LCR (Düşük Karmaşıklık)",
                               by_type.get("LCR", 0), "lcr")],
            [self._metric_cell("Inverted Repeat",
                               by_type.get("Inverted", 0), "inverted"),
             self._metric_cell("Palindrom",
                               by_type.get("Palindrome", 0), "palindrome"),
             self._metric_cell("Interspersed (Transpozon)",
                               by_type.get("Interspersed", 0), "interspersed")],
            [self._metric_cell("Dispersed Repeat",
                               by_type.get("Dispersed", 0), "dispersed"),
             self._metric_cell("Segmental Duplikasyon",
                               by_type.get("Segmental", 0), "segmental"),
             self._metric_cell("ORF / Protein",
                               by_type.get("ORF", 0), "orf")],
        ]
        cards = Table(cards_data, colWidths=[5.5*cm]*3, rowHeights=[2.2*cm]*3)
        cards.setStyle(TableStyle([
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("ALIGN",  (0, 0), (-1, -1), "CENTER"),
            ("LEFTPADDING",  (0, 0), (-1, -1), 4),
            ("RIGHTPADDING", (0, 0), (-1, -1), 4),
            ("TOPPADDING",   (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING",(0, 0), (-1, -1), 4),
        ]))
        story.append(cards)
        story.append(Spacer(1, 0.5*cm))

        # Önemli bulgular kutusu
        findings = self._generate_key_findings()
        if findings:
            story.append(Paragraph("Önemli Bulgular",
                                   self.styles["SubSection"]))
            for finding in findings:
                story.append(Paragraph(f"• {finding}", self.styles["BodyTR"]))

        return story

    def _metric_cell(self, label: str, value: int, color_key: str) -> Table:
        """Yönetici özetindeki metrik kartı."""
        color = PDF_COLORS.get(color_key, PDF_COLORS["accent"])
        cell_data = [
            [Paragraph(f'<font color="{color.hexval()}" size="20"><b>{value}</b></font>',
                       ParagraphStyle("v", alignment=TA_CENTER))],
            [Paragraph(f'<font color="#6B7280" size="8">{label}</font>',
                       ParagraphStyle("l", alignment=TA_CENTER))],
        ]
        t = Table(cell_data, colWidths=[5*cm])
        t.setStyle(TableStyle([
            ("BOX",        (0, 0), (-1, -1), 0.5, color),
            ("BACKGROUND", (0, 0), (-1, -1), PDF_COLORS["bg_light"]),
            ("ALIGN",      (0, 0), (-1, -1), "CENTER"),
            ("VALIGN",     (0, 0), (-1, -1), "MIDDLE"),
            ("LEFTPADDING",(0, 0), (-1, -1), 4),
            ("RIGHTPADDING",(0,0), (-1, -1), 4),
            ("TOPPADDING", (0, 0), (-1, -1), 2),
            ("BOTTOMPADDING",(0,0), (-1, -1), 2),
        ]))
        return t

    # ==================================================================
    # 3. DİZİ BİLGİLERİ
    # ==================================================================

    def _build_sequence_info(self) -> List:
        story = []
        story.append(Paragraph("Dizi Karakterizasyonu",
                               self.styles["SectionTitle"]))

        base_counts = self.seq_stats.get("base_counts", {})
        if base_counts:
            total = sum(base_counts.values()) or 1
            data = [["Baz", "Sayı", "Yüzde"]]
            for base in "ACGT":
                count = base_counts.get(base, 0)
                pct = count / total * 100
                data.append([base, f"{count:,}", f"%{pct:.2f}"])

            tbl = Table(data, colWidths=[4*cm, 4*cm, 4*cm])
            tbl.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), PDF_COLORS["primary"]),
                ("TEXTCOLOR",  (0, 0), (-1, 0), colors.white),
                ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
                ("ALIGN",      (0, 0), (-1, -1), "CENTER"),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1),
                 [colors.white, PDF_COLORS["bg_light"]]),
                ("GRID",       (0, 0), (-1, -1), 0.3, PDF_COLORS["border"]),
                ("FONTSIZE",   (0, 0), (-1, -1), 10),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING",(0,0), (-1, -1), 6),
            ]))
            story.append(tbl)

        return story

    # ==================================================================
    # 4. TRACK VIEW
    # ==================================================================

    def _build_track_section(self) -> List:
        story = []
        story.append(Paragraph("Genomik Track Görselleştirmesi",
                               self.styles["SectionTitle"]))
        story.append(Paragraph(
            "Aşağıdaki şekilde dizinin uzunluğu boyunca tespit edilen tüm "
            "tekrar türleri farklı şeritlerde gösterilmiştir. X ekseni "
            "genomik pozisyonu, Y ekseni ise tekrar tipini temsil eder.",
            self.styles["BodyTR"]))
        story.append(Spacer(1, 0.3*cm))

        img = self._render_track_view()
        if img:
            story.append(img)
            story.append(Paragraph(
                "Şekil 1. Genomik Track View — tüm tekrar türlerinin "
                "konumsal dağılımı.",
                self.styles["Caption"]))

        # Entropi grafiği
        if self.entropy_data:
            story.append(Spacer(1, 0.5*cm))
            story.append(Paragraph("Shannon Entropi Profili",
                                   self.styles["SubSection"]))
            story.append(Paragraph(
                "Shannon entropisi (H = -Σpᵢ log₂ pᵢ) dizinin her bölgesindeki "
                "bilgi yoğunluğunu ölçer. H < 1.5 değerleri düşük karmaşıklı "
                "(LCR) bölgeleri işaret eder.",
                self.styles["BodyTR"]))
            ent_img = self._render_entropy_plot()
            if ent_img:
                story.append(ent_img)
                story.append(Paragraph(
                    "Şekil 2. Shannon entropi profili (50 bp pencereler).",
                    self.styles["Caption"]))

        return story

    # ==================================================================
    # 5. DAĞILIM GRAFİKLERİ
    # ==================================================================

    def _build_distribution_section(self) -> List:
        story = []
        story.append(Paragraph("Tekrar Türü Dağılımı",
                               self.styles["SectionTitle"]))

        # Pasta + bar yan yana
        pie_img = self._render_pie_chart()
        bar_img = self._render_type_bar()

        if pie_img and bar_img:
            charts_table = Table([[pie_img, bar_img]],
                                 colWidths=[8*cm, 8*cm])
            charts_table.setStyle(TableStyle([
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("ALIGN",  (0, 0), (-1, -1), "CENTER"),
            ]))
            story.append(charts_table)
            story.append(Paragraph(
                "Şekil 3. Sol: tür yüzde dağılımı. Sağ: mutlak sayı dağılımı.",
                self.styles["Caption"]))

        return story

    # ==================================================================
    # 6. TEKRAR DETAYLARI
    # ==================================================================

    def _build_repeat_details(self) -> List:
        story = []
        story.append(Paragraph("Tekrar Bulguları Detayı",
                               self.styles["SectionTitle"]))

        by_type = self.summary.get("by_type", {})
        if not by_type:
            story.append(Paragraph("Hiç tekrar tespit edilmedi.",
                                   self.styles["BodyTR"]))
            return story

        # Her tür için kısa açıklama + ilk 5 örnek
        type_explanations = {
            "SSR": "Mikrosatellit (Simple Sequence Repeat) — 1-6 bp uzunluğundaki "
                   "kısa birim tekrarlarıdır. Adli tıpta DNA parmak izi, hastalık "
                   "biyobelirteçleri için kullanılır.",
            "Minisatellite": "10-100 bp uzunluğundaki birim tekrarlarıdır. "
                             "Klasik VNTR profilleri buradan elde edilir.",
            "LCR": "Düşük karmaşıklı bölgeler (Shannon entropisi H < 1.5). "
                   "Poly-A kuyrukları, coiled-coil yapılar bu kategoridedir.",
            "Inverted": "Bir bölgenin ters tamamlayıcısının yakınlarda tekrar "
                        "etmesidir. Stem-loop yapıları, transpozon TIR'ları.",
            "Palindrome": "Diziye eşit ters tamamlayıcılı bölgeler. Restriksiyon "
                          "enzim tanıma yerleri, protein bağlanma motifleri.",
            "Dispersed": "Genomun farklı bölgelerinde benzer dizi blokları. "
                         "Gen ailelerinin evrimsel izlerini taşır.",
            "Segmental": "1.000+ bp uzunluğunda, %90+ benzerlik gösteren büyük "
                         "duplikasyonlar. Hastalık genleriyle ilişkilidir.",
            "Interspersed": "Bilinen transpozon ve mobil element motifleri "
                            "(Alu, LINE-1, SINE, LTR vb.).",
            "ORF": "Open Reading Frame — ATG'den stop kodonuna potansiyel "
                   "protein kodlayan bölgeler.",
        }

        for type_name in ["SSR", "Minisatellite", "LCR", "Inverted",
                          "Palindrome", "Dispersed", "Segmental",
                          "Interspersed", "ORF"]:
            count = by_type.get(type_name, 0)
            if count == 0:
                continue

            story.append(Paragraph(f"{type_name}  ({count} adet)",
                                   self.styles["SubSection"]))
            if type_name in type_explanations:
                story.append(Paragraph(type_explanations[type_name],
                                       self.styles["BodyTR"]))

            # İlk 5 örneği tablo olarak ver
            samples = [r for r in self.results
                       if r.repeat_type.value == type_name][:5]
            if samples:
                rows = [["Konum", "Uzunluk", "Detay"]]
                for r in samples:
                    detail = self._format_detail(r)
                    rows.append([
                        f"{r.start_pos:,}–{r.end_pos:,}",
                        f"{r.length:,} bp",
                        detail,
                    ])
                tbl = Table(rows, colWidths=[3.5*cm, 2.5*cm, 9.5*cm])
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), PDF_COLORS["primary"]),
                    ("TEXTCOLOR",  (0, 0), (-1, 0), colors.white),
                    ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
                    ("FONTSIZE",   (0, 0), (-1, -1), 8),
                    ("ALIGN",      (0, 0), (-1, -1), "LEFT"),
                    ("VALIGN",     (0, 0), (-1, -1), "TOP"),
                    ("ROWBACKGROUNDS", (0, 1), (-1, -1),
                     [colors.white, PDF_COLORS["bg_light"]]),
                    ("GRID",       (0, 0), (-1, -1), 0.3, PDF_COLORS["border"]),
                    ("TOPPADDING", (0, 0), (-1, -1), 4),
                    ("BOTTOMPADDING",(0,0), (-1, -1), 4),
                    ("LEFTPADDING",(0, 0), (-1, -1), 6),
                    ("RIGHTPADDING",(0,0), (-1, -1), 6),
                ]))
                story.append(tbl)
            story.append(Spacer(1, 0.3*cm))

        return story

    def _format_detail(self, r: RepeatRecord) -> str:
        """Tekrar tipine göre kısa detay metni."""
        parts = []
        if r.unit:
            unit_show = (r.unit[:25] + "…") if len(r.unit) > 25 else r.unit
            parts.append(f"birim: {unit_show}")
        if r.copies and r.copies > 1:
            parts.append(f"{r.copies:.0f} kopya")
        if r.identity is not None:
            parts.append(f"%{r.identity} kimlik")
        if r.entropy is not None:
            parts.append(f"H={r.entropy:.2f}")
        if r.motif_name:
            mn = (r.motif_name[:30] + "…") if len(r.motif_name) > 30 else r.motif_name
            parts.append(mn)
        return ", ".join(parts) if parts else "—"

    # ==================================================================
    # 7. MOTİF KATEGORİLERİ
    # ==================================================================

    def _build_motif_section(self) -> List:
        story = []
        story.append(Paragraph("Transpozon ve Motif Analizi",
                               self.styles["SectionTitle"]))

        by_cat = self.summary.get("by_category", {})
        if not by_cat:
            return story

        story.append(Paragraph(
            f"Toplam <b>{self.motifs_count}</b> motif veritabanında aratılmış "
            f"ve <b>{sum(by_cat.values())}</b> eşleşme bulunmuştur. Eşleşmeler "
            f"aşağıdaki kategorilerde dağılmaktadır:",
            self.styles["BodyTR"]))
        story.append(Spacer(1, 0.3*cm))

        # Kategori grafiği
        cat_img = self._render_category_chart()
        if cat_img:
            story.append(cat_img)
            story.append(Paragraph(
                "Şekil 4. Motif kategorilerine göre eşleşme dağılımı.",
                self.styles["Caption"]))

        # Tablo
        story.append(Spacer(1, 0.3*cm))
        rows = [["Kategori", "Eşleşme Sayısı", "Yüzde"]]
        total = sum(by_cat.values()) or 1
        for cat, count in sorted(by_cat.items(), key=lambda x: -x[1]):
            rows.append([cat, str(count), f"%{count/total*100:.1f}"])

        tbl = Table(rows, colWidths=[6*cm, 4*cm, 4*cm])
        tbl.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), PDF_COLORS["primary"]),
            ("TEXTCOLOR",  (0, 0), (-1, 0), colors.white),
            ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
            ("ALIGN",      (0, 0), (-1, -1), "CENTER"),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1),
             [colors.white, PDF_COLORS["bg_light"]]),
            ("GRID",       (0, 0), (-1, -1), 0.3, PDF_COLORS["border"]),
            ("FONTSIZE",   (0, 0), (-1, -1), 9),
            ("TOPPADDING", (0, 0), (-1, -1), 6),
            ("BOTTOMPADDING",(0,0), (-1, -1), 6),
        ]))
        story.append(tbl)
        return story

    # ==================================================================
    # 8. ORF / PROTEİN
    # ==================================================================

    def _build_orf_section(self) -> List:
        story = []
        story.append(Paragraph("ORF ve Protein Analizi",
                               self.styles["SectionTitle"]))

        orf_sum = self.summary.get("orf_summary", {})
        if not orf_sum:
            return story

        story.append(Paragraph(
            f"Dizi 6 reading frame'de taranmış ve <b>{orf_sum.get('count', 0)}</b> "
            f"adet açık okuma çerçevesi (ORF) tespit edilmiştir. Bulunan "
            f"proteinlerin ortalama özellikleri:",
            self.styles["BodyTR"]))
        story.append(Spacer(1, 0.3*cm))

        # Özet metrikleri
        metric_data = [
            ["Metrik", "Değer"],
            ["Toplam ORF",          f"{orf_sum.get('count', 0)}"],
            ["En uzun protein",     f"{orf_sum.get('longest_aa', 0)} AA"],
            ["En kısa protein",     f"{orf_sum.get('shortest_aa', 0)} AA"],
            ["Ortalama uzunluk",    f"{orf_sum.get('avg_aa', 0)} AA"],
            ["Ortalama MW",         f"{orf_sum.get('avg_mw', 0):,.1f} Da"],
            ["Ortalama pI",         f"{orf_sum.get('avg_pI', 0):.2f}"],
            ["Ortalama GRAVY",      f"{orf_sum.get('avg_gravy', 0):+.3f}"],
        ]
        tbl = Table(metric_data, colWidths=[7*cm, 7*cm])
        tbl.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), PDF_COLORS["primary"]),
            ("TEXTCOLOR",  (0, 0), (-1, 0), colors.white),
            ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
            ("ALIGN",      (0, 0), (-1, -1), "CENTER"),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1),
             [colors.white, PDF_COLORS["bg_light"]]),
            ("GRID",       (0, 0), (-1, -1), 0.3, PDF_COLORS["border"]),
            ("FONTSIZE",   (0, 0), (-1, -1), 10),
            ("TOPPADDING", (0, 0), (-1, -1), 6),
            ("BOTTOMPADDING",(0,0), (-1, -1), 6),
        ]))
        story.append(tbl)
        story.append(Spacer(1, 0.4*cm))

        # Aminoasit kompozisyon grafiği
        if orf_sum.get("aa_composition"):
            story.append(Paragraph("Aminoasit Kompozisyonu (Tüm ORF'ler)",
                                   self.styles["SubSection"]))
            aa_img = self._render_aa_composition(orf_sum["aa_composition"])
            if aa_img:
                story.append(aa_img)
                story.append(Paragraph(
                    "Şekil 5. Bulunan tüm proteinlerin birleşik aminoasit dağılımı.",
                    self.styles["Caption"]))

        # En uzun 10 protein tablosu
        story.append(Spacer(1, 0.5*cm))
        story.append(Paragraph("En Uzun 10 Protein", self.styles["SubSection"]))
        sorted_orfs = sorted(self.orf_results,
                             key=lambda x: x.protein_length or 0,
                             reverse=True)[:10]
        if sorted_orfs:
            rows = [["#", "Konum", "Strand/Frame", "Uzunluk",
                     "MW (Da)", "pI", "GRAVY"]]
            for i, o in enumerate(sorted_orfs, 1):
                rows.append([
                    str(i),
                    f"{o.start_pos:,}–{o.end_pos:,}",
                    f"{o.strand}{abs(o.frame) if o.frame else '?'}",
                    f"{o.protein_length} AA",
                    f"{o.mol_weight:,.0f}" if o.mol_weight else "—",
                    f"{o.pI:.2f}" if o.pI else "—",
                    f"{o.gravy:+.2f}" if o.gravy is not None else "—",
                ])
            tbl = Table(rows, colWidths=[1*cm, 3*cm, 2.2*cm, 2*cm,
                                          2.5*cm, 1.5*cm, 1.8*cm])
            tbl.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), PDF_COLORS["primary"]),
                ("TEXTCOLOR",  (0, 0), (-1, 0), colors.white),
                ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTSIZE",   (0, 0), (-1, -1), 8),
                ("ALIGN",      (0, 0), (-1, -1), "CENTER"),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1),
                 [colors.white, PDF_COLORS["bg_light"]]),
                ("GRID",       (0, 0), (-1, -1), 0.3, PDF_COLORS["border"]),
                ("TOPPADDING", (0, 0), (-1, -1), 4),
                ("BOTTOMPADDING",(0,0), (-1, -1), 4),
            ]))
            story.append(tbl)

        return story

    # ==================================================================
    # 9. SONUÇ
    # ==================================================================

    def _build_conclusion(self) -> List:
        story = []
        story.append(Paragraph("Sonuç ve Yorum", self.styles["SectionTitle"]))

        conclusion = self._generate_conclusion()
        for paragraph in conclusion:
            story.append(Paragraph(paragraph, self.styles["BodyTR"]))
            story.append(Spacer(1, 0.2*cm))

        return story

    # ==================================================================
    # OTOMATİK YORUM ÜRETİCİLERİ
    # ==================================================================

    def _comment_gc(self, gc: float) -> str:
        if gc < 35:
            return ("Bu değer düşük GC içeriği aralığındadır — "
                    "AT zengin organizmalar (örn. Plasmodium, bazı bakteriler) "
                    "için tipiktir.")
        elif gc > 65:
            return ("Bu değer yüksek GC içeriği aralığındadır — "
                    "Streptomyces gibi GC zengin bakterileri ya da memeli "
                    "GC-zengin izokorlarını işaret edebilir.")
        else:
            return ("Bu değer ortalama GC içeriği aralığındadır ve "
                    "memeli/insan genomları için tipiktir.")

    def _comment_coverage(self, cov: float) -> str:
        if cov < 5:
            return ("Düşük kapsam, kodlayıcı bölge ağırlıklı (örn. cDNA, "
                    "tek gen) bir dizi olduğunu düşündürür.")
        elif cov > 50:
            return ("Yüksek kapsam, dizinin büyük bölümünün tekrarlı "
                    "elementlerden oluştuğunu gösterir — "
                    "tipik memeli genomu özelliği (~%50 tekrar).")
        else:
            return ("Orta düzey kapsam, karışık (kodlayıcı + tekrar) bir "
                    "genomik bölgeyi yansıtır.")

    def _generate_key_findings(self) -> List[str]:
        """En önemli 3-5 bulguyu otomatik üretir."""
        findings = []
        by_type = self.summary.get("by_type", {})
        by_cat  = self.summary.get("by_category", {})

        # En çok bulunan tekrar türü
        if by_type:
            top_type = max(by_type.items(), key=lambda x: x[1])
            findings.append(
                f"En sık tespit edilen tekrar türü <b>{top_type[0]}</b> "
                f"({top_type[1]} adet) olmuştur."
            )

        # Segmental duplikasyon varsa
        seg = by_type.get("Segmental", 0)
        if seg > 0:
            findings.append(
                f"<b>{seg}</b> adet segmental duplikasyon tespit edilmesi, "
                f"dizinin evrimsel açıdan önemli rekombinasyon noktaları "
                f"içerdiğini gösterir."
            )

        # ORF bulgusu
        orf_sum = self.summary.get("orf_summary", {})
        if orf_sum.get("count", 0) > 0:
            findings.append(
                f"<b>{orf_sum['count']}</b> potansiyel protein kodlayıcı "
                f"bölge (ORF) tespit edilmiş, en uzunu "
                f"<b>{orf_sum.get('longest_aa', 0)} aminoasitliktir</b>."
            )

        # En çok eşleşen motif kategorisi
        if by_cat:
            top_cat = max(by_cat.items(), key=lambda x: x[1])
            findings.append(
                f"Motif kategorileri arasında <b>{top_cat[0]}</b> "
                f"({top_cat[1]} eşleşme) baskındır."
            )

        # Yüksek kapsam uyarısı
        cov = self.summary.get("coverage_percent", 0)
        if cov > 60:
            findings.append(
                f"Dizinin %{cov}'sı tekrarlarla kaplı — bu, gen yoğunluğunun "
                f"düşük olabileceğini düşündürür."
            )

        return findings

    def _generate_conclusion(self) -> List[str]:
        """Detaylı sonuç paragrafları üretir."""
        paragraphs = []
        seq_len = self.seq_stats.get("length", 1)
        gc      = self.seq_stats.get("gc_content", 50)
        cov     = self.summary.get("coverage_percent", 0)
        by_type = self.summary.get("by_type", {})
        orf_sum = self.summary.get("orf_summary", {})

        # Genel değerlendirme
        para1 = (
            f"Bu rapor kapsamında {seq_len:,} bp uzunluğunda bir DNA dizisi "
            f"<b>9 farklı algoritma</b> ile analiz edilmiştir. Dizinin "
            f"%{gc} GC içeriği ve %{cov} tekrar kapsama oranı dikkate "
            f"alındığında, "
        )
        if cov > 50:
            para1 += ("dizinin <b>tipik bir memeli/insan genomik bölgesi</b> "
                      "özellikleri taşıdığı görülmektedir. ")
        elif cov < 10:
            para1 += ("dizinin <b>kodlayıcı yoğunluklu</b> (mRNA/cDNA tarzı) "
                      "bir bölge olabileceği değerlendirilmektedir. ")
        else:
            para1 += ("dizinin <b>karışık genomik özellikler</b> taşıdığı "
                      "anlaşılmaktadır. ")

        # SSR yorumu
        ssr_count = by_type.get("SSR", 0)
        if ssr_count > 0:
            para1 += (
                f"Tespit edilen {ssr_count} mikrosatellit bölgesi, adli tıp "
                f"ve popülasyon genetik çalışmalarında biyobelirteç olarak "
                f"kullanılabilir. "
            )

        paragraphs.append(para1)

        # Yapısal özellik yorumu
        para2_parts = []
        inv = by_type.get("Inverted", 0)
        pal = by_type.get("Palindrome", 0)
        seg = by_type.get("Segmental", 0)

        if inv > 0:
            para2_parts.append(
                f"{inv} adet inverted repeat, dizinin RNA ikincil yapı "
                f"oluşturma potansiyeli taşıdığını ve transpozon TIR'larının "
                f"varlığına işaret edebilir"
            )
        if pal > 0:
            para2_parts.append(
                f"{pal} palindromik bölge restriksiyon enzim hedefleri ve "
                f"protein bağlanma motiflerini içerebilir"
            )
        if seg > 0:
            para2_parts.append(
                f"{seg} segmental duplikasyon evrimsel olarak yeni gen "
                f"oluşumunun (gene birth) izlerini taşıyabilir"
            )

        if para2_parts:
            paragraphs.append(
                "<b>Yapısal özellikler açısından:</b> " +
                ". ".join(para2_parts).capitalize() + "."
            )

        # Protein yorumu
        if orf_sum.get("count", 0) > 0:
            avg_pi    = orf_sum.get("avg_pI", 7.0)
            avg_gravy = orf_sum.get("avg_gravy", 0)

            para3 = (f"Protein analizinde {orf_sum['count']} ORF tespit "
                     f"edilmiş ve ortalama izoelektrik nokta {avg_pi:.2f} "
                     f"olarak hesaplanmıştır. ")
            if avg_pi < 6:
                para3 += ("Ortalamanın asidik olması, "
                          "asidik protein zenginliğine işaret eder. ")
            elif avg_pi > 8:
                para3 += ("Ortalamanın bazik olması, histon ya da "
                          "DNA bağlayıcı proteinlerin baskınlığını "
                          "düşündürebilir. ")

            if avg_gravy > 0:
                para3 += (f"GRAVY skorunun pozitif ({avg_gravy:+.3f}) olması, "
                          f"hidrofobik/membran proteinlerinin baskın "
                          f"olduğunu işaret eder.")
            else:
                para3 += (f"GRAVY skorunun negatif ({avg_gravy:+.3f}) olması, "
                          f"proteinlerin çoğunluğunun hidrofilik "
                          f"(sitozolik veya sekrete edilen) karakterde "
                          f"olduğunu düşündürür.")
            paragraphs.append(para3)

        # Final
        paragraphs.append(
            "<b>Bu rapor</b> Genomik Tekrar Analizörü tarafından otomatik "
            "olarak üretilmiştir. Sonuçların biyolojik yorumu için ek "
            "doğrulama (BLAST, RepeatMasker gibi araçlarla karşılaştırma) "
            "önerilir."
        )

        return paragraphs

    # ==================================================================
    # MATPLOTLIB GRAFİKLERİNİ PNG'YE ÇEVİRME
    # ==================================================================

    def _fig_to_image(self, fig, width=16*cm) -> Optional[Image]:
        """Matplotlib figure → ReportLab Image."""
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=150,
                    bbox_inches="tight", facecolor="white")
        plt.close(fig)
        buf.seek(0)
        # En boy oranı koru
        from PIL import Image as PILImage
        pil_img = PILImage.open(buf)
        ratio = pil_img.height / pil_img.width
        return Image(buf, width=width, height=width*ratio)

    def _render_track_view(self) -> Optional[Image]:
        seq_len = self.seq_stats.get("length", 1)
        if not self.results:
            return None

        fig, ax = plt.subplots(figsize=(11, 4.5))
        ax.set_facecolor("white")
        fig.patch.set_facecolor("white")

        y_levels = {RepeatType.SSR: 8, RepeatType.MINISATELLITE: 7,
                    RepeatType.LCR: 6, RepeatType.INTERSPERSED: 5,
                    RepeatType.INVERTED: 4, RepeatType.PALINDROME: 3,
                    RepeatType.DISPERSED: 2, RepeatType.SEGMENTAL: 1,
                    RepeatType.ORF: 0}
        y_labels = {8: "SSR", 7: "Minisatellit", 6: "LCR",
                    5: "Interspersed", 4: "Inverted", 3: "Palindrome",
                    2: "Dispersed", 1: "Segmental", 0: "ORF"}

        min_w = max(seq_len * 0.001, 1)
        for r in self.results:
            y = y_levels.get(r.repeat_type, 0)
            color = REPEAT_HEX.get(r.repeat_type, "#888")
            w = max(r.length, min_w)
            ax.add_patch(Rectangle(
                (r.start_pos, y - 0.26), w, 0.52,
                facecolor=color, alpha=0.85, edgecolor="none"))

        ax.set_xlim(0, seq_len)
        ax.set_ylim(-0.6, 8.7)

        def fmt_bp(x, _):
            if x >= 1e6: return f"{x/1e6:.1f}M"
            if x >= 1e3: return f"{x/1e3:.0f}k"
            return str(int(x))

        ax.xaxis.set_major_formatter(mticker.FuncFormatter(fmt_bp))
        ax.set_yticks(list(y_labels.keys()))
        ax.set_yticklabels(list(y_labels.values()), fontsize=8)
        ax.set_xlabel("Genomik Pozisyon (bp)", fontsize=10)
        ax.set_title(f"Genomik Track View — {seq_len:,} bp",
                     fontsize=11, fontweight="bold")

        ax.grid(True, axis='x', alpha=0.2, linestyle="--")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        legend_elements = [Patch(facecolor=REPEAT_HEX[t], label=t.value)
                           for t in RepeatType
                           if t in {r.repeat_type for r in self.results}]
        ax.legend(handles=legend_elements, loc="upper right",
                  fontsize=7, ncol=3, framealpha=0.9)

        fig.tight_layout()
        return self._fig_to_image(fig)

    def _render_entropy_plot(self) -> Optional[Image]:
        if not self.entropy_data:
            return None
        positions, entropies = self.entropy_data
        if len(positions) == 0:
            return None

        fig, ax = plt.subplots(figsize=(11, 3.5))
        ax.set_facecolor("white")
        fig.patch.set_facecolor("white")

        ax.fill_between(positions, entropies, 0, alpha=0.25, color="#3498DB")
        ax.plot(positions, entropies, color="#1F6FEB", linewidth=0.9,
                label="Shannon Entropisi H")
        ax.axhline(1.5, color="#E74C3C", linestyle="--", linewidth=1.4,
                   label="LCR Eşiği H=1.5")
        ax.fill_between(positions, entropies, 1.5,
                        where=(entropies < 1.5),
                        color="#E74C3C", alpha=0.35, label="LCR Bölgeler")

        ax.set_ylim(0, 2.15)
        ax.set_xlabel("Genomik Pozisyon (bp)", fontsize=10)
        ax.set_ylabel("Shannon Entropisi H", fontsize=10)
        ax.legend(loc="lower right", fontsize=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, alpha=0.2, linestyle="--")

        fig.tight_layout()
        return self._fig_to_image(fig)

    def _render_pie_chart(self) -> Optional[Image]:
        by_type = self.summary.get("by_type", {})
        if not by_type:
            return None

        fig, ax = plt.subplots(figsize=(6, 6))
        ax.set_facecolor("white")
        fig.patch.set_facecolor("white")

        labels = list(by_type.keys())
        sizes  = list(by_type.values())
        color_map = {
            "SSR": "#E74C3C", "Minisatellite": "#F39C12",
            "LCR": "#9B59B6", "Interspersed": "#3498DB",
            "Inverted": "#2ECC71", "Palindrome": "#F1C40F",
            "Dispersed": "#E67E22", "Segmental": "#FF6B9D",
            "ORF": "#00A8C9"
        }
        clrs = [color_map.get(l, "#888") for l in labels]

        ax.pie(sizes, labels=labels, colors=clrs,
               autopct="%1.1f%%", startangle=140, pctdistance=0.78,
               textprops={"fontsize": 9},
               wedgeprops=dict(width=0.5, edgecolor="white", linewidth=2))
        ax.set_title("Tür Dağılımı", fontsize=11, fontweight="bold")

        fig.tight_layout()
        return self._fig_to_image(fig, width=7.5*cm)

    def _render_type_bar(self) -> Optional[Image]:
        by_type = self.summary.get("by_type", {})
        if not by_type:
            return None

        fig, ax = plt.subplots(figsize=(6, 6))
        ax.set_facecolor("white")
        fig.patch.set_facecolor("white")

        sorted_items = sorted(by_type.items(), key=lambda x: -x[1])
        labels = [s[0] for s in sorted_items]
        sizes  = [s[1] for s in sorted_items]
        color_map = {
            "SSR": "#E74C3C", "Minisatellite": "#F39C12",
            "LCR": "#9B59B6", "Interspersed": "#3498DB",
            "Inverted": "#2ECC71", "Palindrome": "#F1C40F",
            "Dispersed": "#E67E22", "Segmental": "#FF6B9D",
            "ORF": "#00A8C9"
        }
        clrs = [color_map.get(l, "#888") for l in labels]

        bars = ax.barh(labels, sizes, color=clrs, alpha=0.9, edgecolor="none")
        for bar, size in zip(bars, sizes):
            ax.text(bar.get_width() + max(sizes) * 0.01,
                    bar.get_y() + bar.get_height() / 2,
                    str(size), va="center", fontsize=9, fontweight="bold")

        ax.set_xlabel("Sayı", fontsize=10)
        ax.set_title("Tekrar Türü Sayıları", fontsize=11, fontweight="bold")
        ax.invert_yaxis()
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        fig.tight_layout()
        return self._fig_to_image(fig, width=7.5*cm)

    def _render_category_chart(self) -> Optional[Image]:
        by_cat = self.summary.get("by_category", {})
        if not by_cat:
            return None

        fig, ax = plt.subplots(figsize=(11, 4.5))
        ax.set_facecolor("white")
        fig.patch.set_facecolor("white")

        sorted_items = sorted(by_cat.items(), key=lambda x: -x[1])
        labels = [s[0] for s in sorted_items]
        sizes  = [s[1] for s in sorted_items]
        cat_colors = {
            "SINE": "#3498DB", "LINE": "#2980B9", "LTR": "#1ABC9C",
            "DNA_TE": "#16A085", "Satellite": "#E74C3C",
            "Telomere": "#C0392B", "Centromere": "#9B59B6",
            "rRNA": "#F39C12", "tRNA": "#E67E22", "Promoter": "#F1C40F",
            "CRISPR": "#FF6B9D", "Disease": "#FF4757", "Mobile": "#A569BD",
            "Origin": "#48C9B0", "Special": "#5DADE2",
            "Endonuclease": "#F8B739", "Other": "#95A5A6",
        }
        clrs = [cat_colors.get(c, "#888") for c in labels]

        bars = ax.barh(labels, sizes, color=clrs, alpha=0.9, edgecolor="none")
        for bar, size in zip(bars, sizes):
            ax.text(bar.get_width() + max(sizes) * 0.01,
                    bar.get_y() + bar.get_height() / 2,
                    str(size), va="center", fontsize=9, fontweight="bold")

        ax.set_xlabel("Eşleşme Sayısı", fontsize=10)
        ax.set_title("Motif Kategorisi Dağılımı",
                     fontsize=11, fontweight="bold")
        ax.invert_yaxis()
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        fig.tight_layout()
        return self._fig_to_image(fig)

    def _render_aa_composition(self, composition: Dict[str, int]) -> Optional[Image]:
        if not composition:
            return None

        fig, ax = plt.subplots(figsize=(11, 4))
        ax.set_facecolor("white")
        fig.patch.set_facecolor("white")

        aa_order = list("ARNDCEQGHILKMFPSTWYV")
        counts   = [composition.get(aa, 0) for aa in aa_order]
        aa_group_colors = {
            'A': "#A6CEE3", 'V': "#A6CEE3", 'L': "#A6CEE3",
            'I': "#A6CEE3", 'M': "#A6CEE3",
            'F': "#1F78B4", 'W': "#1F78B4", 'Y': "#1F78B4",
            'S': "#B2DF8A", 'T': "#B2DF8A", 'N': "#B2DF8A", 'Q': "#B2DF8A",
            'C': "#33A02C", 'G': "#33A02C", 'P': "#33A02C",
            'D': "#FB9A99", 'E': "#FB9A99",
            'K': "#E31A1C", 'R': "#E31A1C", 'H': "#E31A1C",
        }
        clrs = [aa_group_colors.get(aa, "#888") for aa in aa_order]

        bars = ax.bar(range(len(aa_order)), counts, color=clrs,
                      edgecolor="none", alpha=0.9)
        total = sum(counts) or 1
        for bar, c in zip(bars, counts):
            if c > 0:
                pct = c / total * 100
                ax.text(bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + max(counts) * 0.01,
                        f"{pct:.1f}%", ha="center", va="bottom",
                        fontsize=7)

        ax.set_xticks(range(len(aa_order)))
        ax.set_xticklabels(aa_order, fontsize=10, fontweight="bold")
        ax.set_xlabel("Aminoasit", fontsize=10)
        ax.set_ylabel("Sayı", fontsize=10)
        ax.set_title(f"Aminoasit Kompozisyonu (toplam: {total} AA)",
                     fontsize=11, fontweight="bold")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        fig.tight_layout()
        return self._fig_to_image(fig)
