"""
protein_interpreter.py — AKILLI PROTEİN YORUMCUSU

Her ORF için 5 katmanlı analiz yapar:
  1. Protein tipi tahmini (histon, membran, enzim vb.)
  2. Hastalık riski taraması (poly-Q, poly-A, LCR)
  3. Lokalizasyon tahmini (çekirdek, sitozol, membran...)
  4. Fonksiyonel sınıf tahmini
  5. Doğrulama önerileri

Kullanım:
    from protein_interpreter import interpret_orf
    yorum_metni = interpret_orf(orf_record)
"""
from __future__ import annotations

from collections import Counter
from typing import Dict, List, Tuple


# ══════════════════════════════════════════════════════════════════════════
# AMİNOASİT GRUP TANIMLARI
# ══════════════════════════════════════════════════════════════════════════

HYDROPHOBIC = set("AVLIM")          # Alanin, Valin, Lösin, İzolösin, Met
AROMATIC    = set("FWY")            # Fenilalanin, Triptofan, Tirozin
POLAR       = set("STNQ")           # Serin, Treonin, Asparagin, Glutamin
SPECIAL     = set("CGP")            # Sistein, Glisin, Prolin
NEGATIVE    = set("DE")             # Asparagik, Glutamik
POSITIVE    = set("KRH")            # Lizin, Arginin, Histidin


# ══════════════════════════════════════════════════════════════════════════
# 1. KATMAN: PROTEİN TİPİ TAHMİNİ
# ══════════════════════════════════════════════════════════════════════════

def predict_protein_type(orf) -> List[Tuple[str, float, List[str]]]:
    """
    Protein tipi tahmini yapar.
    Returns: [(tip_adı, olasılık_0-1, gerekçe_listesi), ...] sıralı
    """
    seq = orf.protein_seq or ""
    if not seq:
        return []

    n = len(seq)
    counts = Counter(seq)
    pct = {aa: counts.get(aa, 0) / n * 100 for aa in "ACDEFGHIKLMNPQRSTVWY"}

    pI = orf.pI or 7.0
    gravy = orf.gravy or 0.0

    # Grup yüzdeleri
    pct_hydro = sum(pct[aa] for aa in HYDROPHOBIC)
    pct_arom  = sum(pct[aa] for aa in AROMATIC)
    pct_polar = sum(pct[aa] for aa in POLAR)
    pct_neg   = sum(pct[aa] for aa in NEGATIVE)
    pct_pos   = sum(pct[aa] for aa in POSITIVE)
    pct_KR    = pct.get("K", 0) + pct.get("R", 0)

    candidates = []

    # ── HİSTON-BENZERİ ───────────────────────────────────────────────────
    score = 0
    reasons = []
    if pI > 10:
        score += 0.4
        reasons.append(f"pI {pI:.1f} (çok bazik) — histon karakteri")
    if pct_KR > 22:
        score += 0.3
        reasons.append(f"K+R = %{pct_KR:.1f} (>22 = histon-benzeri)")
    if gravy < -0.4:
        score += 0.2
        reasons.append(f"GRAVY {gravy:+.2f} (hidrofilik)")
    if 50 <= n <= 220:
        score += 0.1
        reasons.append(f"Boyut {n} AA (histon aralığında)")
    if score >= 0.5:
        candidates.append(("Histon-benzeri / kromatin proteini", score, reasons))

    # ── MEMBRAN PROTEİNİ ─────────────────────────────────────────────────
    score = 0
    reasons = []
    if gravy > 0.3:
        score += 0.4
        reasons.append(f"GRAVY {gravy:+.2f} (>0.3 = hidrofobik)")
    if pct_hydro > 45:
        score += 0.3
        reasons.append(f"Hidrofobik AA %{pct_hydro:.1f}")
    if pct_arom > 7:
        score += 0.15
        reasons.append(f"Aromatik AA %{pct_arom:.1f} (zar yüzeyi)")
    # Hidrofobik streak (membran helisi) tespiti
    streak = max_hydrophobic_streak(seq)
    if streak >= 18:
        score += 0.25
        reasons.append(f"{streak} AA'lik hidrofobik segment (transmembran helisi?)")
    if score >= 0.5:
        candidates.append(("Membran proteini / Transporter", score, reasons))

    # ── DNA / RNA BAĞLAYICI ──────────────────────────────────────────────
    score = 0
    reasons = []
    if pI > 8.5 and gravy < 0:
        score += 0.4
        reasons.append(f"pI {pI:.1f} bazik + hidrofilik")
    if pct_pos > 15:
        score += 0.3
        reasons.append(f"Pozitif AA %{pct_pos:.1f} (DNA fosfat omurgasına bağlanır)")
    if pct.get("R", 0) > 8:
        score += 0.15
        reasons.append(f"R %{pct['R']:.1f} (zinc finger / arginine-rich)")
    if score >= 0.5 and not any(c[0].startswith("Histon") for c in candidates):
        candidates.append(("DNA/RNA bağlayıcı protein", score, reasons))

    # ── DİSÜLFİT-ZENGİN SALGI / ANTİKOR-BENZERİ ─────────────────────────
    score = 0
    reasons = []
    if pct.get("C", 0) > 4:
        score += 0.4
        reasons.append(f"Sistein %{pct['C']:.1f} (>4 = çoklu disülfit köprü)")
    if pct.get("C", 0) > 6:
        score += 0.2
        reasons.append("Çok yüksek sistein — toksin/antimikrobiyal olabilir")
    if 50 <= n <= 300 and pct.get("C", 0) > 4:
        score += 0.15
        reasons.append(f"Boyut {n} AA (salgı protein aralığı)")
    if score >= 0.5:
        candidates.append(("Disülfit-zengin salgı proteini / Toksin", score, reasons))

    # ── KOLLAJEN-BENZERİ ─────────────────────────────────────────────────
    score = 0
    reasons = []
    if pct.get("G", 0) > 25:
        score += 0.5
        reasons.append(f"Glisin %{pct['G']:.1f} (>25 = kollajen üçlü helis)")
    if pct.get("P", 0) > 12:
        score += 0.3
        reasons.append(f"Prolin %{pct['P']:.1f} (kollajen Y pozisyonu)")
    # G-X-Y motifi
    if has_gxy_pattern(seq):
        score += 0.2
        reasons.append("G-X-Y tekrarlı motif tespit edildi")
    if score >= 0.6:
        candidates.append(("Kollajen-benzeri yapısal protein", score, reasons))

    # ── ANTİMİKROBİYAL PEPTİD ────────────────────────────────────────────
    score = 0
    reasons = []
    if 12 <= n <= 50:
        score += 0.3
        reasons.append(f"Kısa peptid ({n} AA)")
    if pI > 9 and pct.get("C", 0) > 4:
        score += 0.4
        reasons.append("Bazik + sistein zengin (defensin-benzeri)")
    if pct_pos > 25 and gravy > -0.5 and n < 100:
        score += 0.3
        reasons.append("Pozitif yüklü, kısa, dengeli hidropati")
    if score >= 0.5:
        candidates.append(("Antimikrobiyal peptid (AMP)", score, reasons))

    # ── İNTRİNSİK DÜZENSİZ PROTEİN (IDP) ─────────────────────────────────
    score = 0
    reasons = []
    pct_PE_QS = pct.get("P", 0) + pct.get("E", 0) + pct.get("Q", 0) + pct.get("S", 0)
    if pct_PE_QS > 30:
        score += 0.4
        reasons.append(f"P+E+Q+S = %{pct_PE_QS:.1f} (IDP göstergesi)")
    if pct_hydro < 35 and pct_arom < 5:
        score += 0.3
        reasons.append("Düşük hidrofobik + aromatik (katlanma yok)")
    # Düşük karmaşıklık testi
    unique_aa = len([aa for aa, c in counts.items() if c >= 2])
    if unique_aa < 12 and n > 50:
        score += 0.2
        reasons.append(f"Sadece {unique_aa} farklı AA çoğunlukta (düşük karmaşıklık)")
    if score >= 0.5:
        candidates.append(("İntrinsik düzensiz protein (IDP)", score, reasons))

    # ── ENZİM (genel sitozolik) ──────────────────────────────────────────
    score = 0
    reasons = []
    if 4.5 <= pI <= 8.5 and -0.6 <= gravy <= 0.2:
        score += 0.35
        reasons.append(f"Dengeli pI {pI:.1f} ve GRAVY {gravy:+.2f}")
    if 100 <= n <= 600:
        score += 0.15
        reasons.append(f"Tipik enzim/globüler boyut ({n} AA)")
    if pct.get("H", 0) > 2.5:
        score += 0.1
        reasons.append(f"Histidin %{pct['H']:.1f} (katalitik bölge?)")
    if pct.get("S", 0) > 6:
        score += 0.1
        reasons.append("Yüksek serin (fosforilasyon hedefi / serin proteaz?)")
    if score >= 0.4 and not candidates:
        candidates.append(("Sitozolik enzim / Globüler protein", score, reasons))

    # ── FALLBACK: GENERİK PROTEİN (hiçbir tipi tutmadıysa) ───────────────
    if not candidates and n >= 50:
        # Pİ'ye göre genel sınıflandırma yap
        fallback_reasons = []
        if pI < 5.5:
            fallback_name = "Asidik çözünür protein"
            fallback_reasons.append(f"pI {pI:.1f} (asidik karakter)")
            fallback_reasons.append("Lizozom, mide veya sekretuvar olabilir")
        elif pI > 8.5:
            fallback_name = "Bazik çözünür protein"
            fallback_reasons.append(f"pI {pI:.1f} (bazik karakter)")
            fallback_reasons.append("Çekirdek veya ribozomal olabilir")
        else:
            fallback_name = "Çok-fonksiyonlu / karma karakterli protein"
            fallback_reasons.append(f"pI {pI:.1f}, GRAVY {gravy:+.2f} (dengeli)")
            fallback_reasons.append("Birden fazla domain barındırabilir")
            fallback_reasons.append("BLAST ile homolog karşılaştırma şart")

        if gravy > 0:
            fallback_reasons.append(f"GRAVY {gravy:+.2f} → kısmen hidrofobik")
        else:
            fallback_reasons.append(f"GRAVY {gravy:+.2f} → suda çözünür")

        candidates.append((fallback_name, 0.45, fallback_reasons))

    # Sırala (en yüksek skor üstte) ve normalize et
    candidates.sort(key=lambda x: -x[1])
    candidates = candidates[:3]  # En yüksek 3 tahmin

    # Skorları olasılığa çevir (max 1.0)
    candidates = [(name, min(s, 1.0), reasons) for name, s, reasons in candidates]

    return candidates


def max_hydrophobic_streak(seq: str) -> int:
    """En uzun ardışık hidrofobik segmenti bul."""
    max_len = 0
    current = 0
    for aa in seq:
        if aa in HYDROPHOBIC or aa in AROMATIC:
            current += 1
            max_len = max(max_len, current)
        else:
            current = 0
    return max_len


def has_gxy_pattern(seq: str) -> bool:
    """G-X-Y motifinin (kollajen) varlığını test eder."""
    count_gxy = 0
    for i in range(0, len(seq) - 2, 3):
        if seq[i] == 'G':
            count_gxy += 1
    # 3 ardışık G-X-X yapısı
    return count_gxy / max(len(seq) // 3, 1) > 0.20


# ══════════════════════════════════════════════════════════════════════════
# 2. KATMAN: HASTALIK RİSKİ TARAMASI
# ══════════════════════════════════════════════════════════════════════════

def screen_disease_risk(orf) -> List[Tuple[str, str, str]]:
    """
    Hastalık-ilişkili özellikleri tara.
    Returns: [(seviye, başlık, açıklama), ...] seviyeleri: ⚠️/✓/❌
    """
    seq = orf.protein_seq or ""
    n = len(seq)
    findings = []

    if not seq:
        return findings

    # ── POLY-Q TEKRARI (Huntington, SCA, SBMA) ──────────────────────────
    poly_q = max_repeat_streak(seq, 'Q')
    if poly_q >= 36:
        findings.append((
            "⚠️ KRİTİK",
            f"Poly-Q tekrarı: {poly_q} ardışık Q",
            "Patolojik aralık (>36)! Huntington, SCA1/2/3/7, SBMA gibi "
            "trinükleotit hastalıkları riski. Klinik değerlendirme gerekli."
        ))
    elif 26 <= poly_q < 36:
        findings.append((
            "⚠️ DİKKAT",
            f"Poly-Q: {poly_q} ardışık Q",
            "Risk aralığında (26-35). Hasta değil ama çocuklarda genişleme "
            "olabilir. Aile taraması düşünülebilir."
        ))

    # ── POLY-A TEKRARI ──────────────────────────────────────────────────
    poly_a = max_repeat_streak(seq, 'A')
    if poly_a >= 15:
        findings.append((
            "⚠️ DİKKAT",
            f"Poly-A tekrarı: {poly_a} ardışık A",
            "HOXD13 (synpolydactyly), PHOX2B (CCHS) gibi poly-alanin "
            "hastalıkları ile ilişkili olabilir."
        ))

    # ── POLY-G TEKRARI (Parkinson, ALS) ──────────────────────────────────
    poly_g = max_repeat_streak(seq, 'G')
    if poly_g >= 20:
        findings.append((
            "⚠️ DİKKAT",
            f"Poly-G tekrarı: {poly_g} ardışık G",
            "α-Synuclein (Parkinson) ve C9orf72 (ALS/FTD) gibi nörodejeneratif "
            "hastalıkları çağrıştıran bir özellik."
        ))

    # ── POLY-N TEKRARI (Frajil X, FXTAS) ─────────────────────────────────
    poly_n = max_repeat_streak(seq, 'N')
    if poly_n >= 15:
        findings.append((
            "⚠️ DİKKAT",
            f"Poly-N tekrarı: {poly_n} ardışık N",
            "Asparagin tekrarları protein agregasyonu ile ilişkili "
            "(maya prion proteini gibi)."
        ))

    # ── PROTEİN AGREGASYON SKORU (LCR analizi) ──────────────────────────
    counts = Counter(seq)
    if n >= 30:
        # En sık 2 AA'in toplamı (LCR göstergesi)
        top2 = sum(c for _, c in counts.most_common(2))
        diversity = top2 / n * 100
        if diversity > 50:
            findings.append((
                "⚠️ AGREGASYON",
                f"Düşük dizi karmaşıklığı (en sık 2 AA = %{diversity:.0f})",
                "Protein agregasyon eğilimi yüksek olabilir. Alzheimer/Parkinson "
                "tipi nörodejeneratif proteinlerin işareti olabilir."
            ))

    # ── HİDROFOBİK STREAK (yanlış katlanma) ─────────────────────────────
    hydrophobic_run = max_hydrophobic_streak(seq)
    if hydrophobic_run >= 30:
        findings.append((
            "⚠️ DİKKAT",
            f"Çok uzun hidrofobik segment ({hydrophobic_run} AA)",
            "Eğer membran proteini DEĞİLSE, yanlış katlanma riski. "
            "Amyloid oluşumuna yatkın olabilir."
        ))

    # ── BENİGN BULGU ──────────────────────────────────────────────────────
    if not findings:
        findings.append((
            "✅ TEMİZ",
            "Hastalık-ilişkili belirgin işaret yok",
            f"Poly-Q: {poly_q}, Poly-A: {poly_a}, "
            f"hidrofobik streak: {hydrophobic_run} AA. Tümü normal aralıkta."
        ))

    return findings


def max_repeat_streak(seq: str, aa: str) -> int:
    """Tek bir AA'nın en uzun ardışık tekrarını bul."""
    max_len = 0
    current = 0
    for c in seq:
        if c == aa:
            current += 1
            max_len = max(max_len, current)
        else:
            current = 0
    return max_len


# ══════════════════════════════════════════════════════════════════════════
# 3. KATMAN: LOKALİZASYON TAHMİNİ
# ══════════════════════════════════════════════════════════════════════════

def predict_localization(orf) -> Tuple[str, float, List[str]]:
    """
    Hücrede nerede çalışacağını tahmin et.
    Returns: (lokasyon, olasılık, gerekçeler)
    """
    seq = orf.protein_seq or ""
    if not seq:
        return ("Bilinmiyor", 0.0, [])

    n = len(seq)
    counts = Counter(seq)
    pct = {aa: counts.get(aa, 0) / n * 100 for aa in "ACDEFGHIKLMNPQRSTVWY"}

    pI = orf.pI or 7.0
    gravy = orf.gravy or 0.0
    pct_hydro = sum(pct[aa] for aa in HYDROPHOBIC)
    pct_KR = pct.get("K", 0) + pct.get("R", 0)
    cys_pct = pct.get("C", 0)

    # N-terminus özellikleri (sinyal peptidi için)
    n_term = seq[:25] if n >= 25 else seq
    n_term_hydro = sum(1 for aa in n_term if aa in HYDROPHOBIC) / len(n_term) * 100
    n_term_pos = sum(1 for aa in n_term if aa in POSITIVE) / len(n_term) * 100

    candidates = []

    # ── ÇEKİRDEK ────────────────────────────────────────────────────────
    score = 0
    reasons = []
    if pI > 8 and gravy < 0:
        score += 0.4
        reasons.append(f"Bazik (pI {pI:.1f}) + hidrofilik → DNA bağlama")
    if pct_KR > 18:
        score += 0.25
        reasons.append(f"K+R %{pct_KR:.1f} (NLS sinyalı?)")
    if pct.get("S", 0) + pct.get("P", 0) > 15:
        score += 0.15
        reasons.append("Yüksek S+P (regülasyon hedefi)")
    if score >= 0.4:
        candidates.append(("Çekirdek (Nucleus)", score, reasons))

    # ── HÜCRE ZARI ──────────────────────────────────────────────────────
    score = 0
    reasons = []
    streak = max_hydrophobic_streak(seq)
    if streak >= 18:
        score += 0.5
        reasons.append(f"{streak} AA hidrofobik segment (TM helisi)")
    if gravy > 0.3:
        score += 0.3
        reasons.append(f"GRAVY {gravy:+.2f} (>0.3 hidrofobik)")
    if pct_hydro > 45:
        score += 0.2
        reasons.append(f"Hidrofobik %{pct_hydro:.1f}")
    if score >= 0.4:
        candidates.append(("Hücre zarı (Plasma membrane)", score, reasons))

    # ── ENDOPLAZMİK RETİKULUM / SALGI YOLU ──────────────────────────────
    score = 0
    reasons = []
    # Sinyal peptidi: N-terminusta hidrofobik segment
    if n_term_hydro > 50:
        score += 0.4
        reasons.append(f"N-terminus hidrofobik %{n_term_hydro:.0f} (sinyal peptidi?)")
    if cys_pct > 4:
        score += 0.3
        reasons.append(f"Cys %{cys_pct:.1f} (disülfit — ER'de oluşur)")
    if n_term_pos > 8 and n_term_hydro > 40:
        score += 0.2
        reasons.append("N-terminus pozitif + hidrofobik → klasik sinyal peptidi")
    if score >= 0.4:
        candidates.append(("Salgı yolu (ER → Golgi → Dışarı)", score, reasons))

    # ── MİTOKONDRİ ──────────────────────────────────────────────────────
    score = 0
    reasons = []
    # Mitokondriyal hedefleme dizisi: pozitif + hidroksil
    if n_term_pos > 12 and n >= 30:
        n_term_oh = sum(1 for aa in n_term if aa in "ST") / len(n_term) * 100
        if n_term_oh > 12:
            score += 0.5
            reasons.append("N-terminus pozitif + S/T zengin (MTS sinyali?)")
    if score >= 0.4:
        candidates.append(("Mitokondri", score, reasons))

    # ── SİTOZOL (varsayılan) ─────────────────────────────────────────────
    if not candidates:
        score = 0.5
        reasons = []
        if 5 <= pI <= 8 and -0.5 <= gravy <= 0.2:
            score = 0.7
            reasons.append(f"Dengeli pI ve GRAVY → çözünür sitozolik")
        candidates.append(("Sitozol (varsayılan)", score, reasons))

    # En yüksek skoru döndür
    candidates.sort(key=lambda x: -x[1])
    return candidates[0]


# ══════════════════════════════════════════════════════════════════════════
# 4. KATMAN: FONKSİYONEL SINIF TAHMİNİ
# ══════════════════════════════════════════════════════════════════════════

def predict_function(orf, type_predictions, localization) -> List[str]:
    """Tip + lokalizasyon → olası fonksiyon."""
    suggestions = []
    seq = orf.protein_seq or ""
    n = len(seq)

    if not type_predictions:
        return ["Fonksiyon belirlenemedi (BLAST analizi öneriliyor)"]

    top_type = type_predictions[0][0]
    loc = localization[0] if localization else ""

    # Tipe göre fonksiyon önerileri
    if "Histon" in top_type:
        suggestions.extend([
            "🧬 DNA paketleme (nükleozom)",
            "🧬 Kromatin yapısı / epigenetik düzenleme",
            "🧬 Histon modifikasyonları (asetilizasyon, metilasyon)",
        ])
    elif "Membran" in top_type:
        suggestions.extend([
            "🧪 İyon kanalı / transporter",
            "🧪 Reseptör (GPCR, RTK)",
            "🧪 Adezyon proteini",
            "🧪 Membran enzimi",
        ])
    elif "DNA/RNA bağlayıcı" in top_type:
        suggestions.extend([
            "🧬 Transkripsiyon faktörü",
            "🧬 Ribozomal protein",
            "🧬 RNA-bağlayıcı protein (splicing, translation)",
            "🧬 DNA tamiri proteini",
        ])
    elif "Disülfit" in top_type:
        suggestions.extend([
            "🦠 Antikor (immunoglobulin)",
            "🦠 Sitokin / hormon",
            "🦠 Salgı enzimi (proteaz, nukleaz)",
            "🦠 Toksin / venom proteini",
        ])
    elif "Kollajen" in top_type:
        suggestions.extend([
            "📜 Kollajen (Tip I, II, III...)",
            "📜 Bazal membran proteini",
            "📜 Yapısal ekstrasellüler matriks",
        ])
    elif "Antimikrobiyal" in top_type:
        suggestions.extend([
            "🦠 Defensin / katelisidin",
            "🦠 Antibakteriyel peptid",
            "🦠 İmmün savunma molekülü",
        ])
    elif "İntrinsik düzensiz" in top_type:
        suggestions.extend([
            "🌀 Sinyal hub proteini",
            "🌀 Transkripsiyonel ko-aktivatör",
            "🌀 Faz ayrılımı (LLPS) proteini",
            "🌀 Şaperon (chaperone)",
        ])
    elif "enzim" in top_type.lower() or "Sitozolik" in top_type or "Globüler" in top_type:
        # Lokasyona göre detaylandır
        if "Sitozol" in loc:
            suggestions.extend([
                "🧪 Metabolik enzim (kinaz, fosfataz)",
                "🧪 Glikoliz / Krebs döngüsü enzimi",
                "🧪 Sinyal iletimi (GTPase)",
            ])
        elif "Çekirdek" in loc:
            suggestions.extend([
                "🧬 DNA polimeraz / RNA polimeraz",
                "🧬 Topoizomeraz / helicase",
                "🧬 mRNA işleme enzimi",
            ])
        elif "Mitokondri" in loc:
            suggestions.extend([
                "⚡ Elektron transfer zinciri",
                "⚡ ATP sentaz",
                "⚡ Oksidatif fosforilasyon",
            ])
        elif "ER" in loc or "Salgı" in loc:
            suggestions.extend([
                "📦 Şaperon (BiP, calnexin)",
                "📦 Glikolizasyon enzimi",
                "📦 Salgı enzimi (proteaz)",
            ])
    elif "Asidik çözünür" in top_type:
        suggestions.extend([
            "🧪 Lizozomal enzim (asit fosfataz, hidrolaz)",
            "🧪 Salgı proteini (asidik glikoprotein)",
            "🧪 Albümin-benzeri taşıyıcı protein",
        ])
    elif "Bazik çözünür" in top_type:
        suggestions.extend([
            "🧬 Ribozomal protein",
            "🧬 Çekirdek lokalize regülatör",
            "🧬 RNA-bağlayıcı protein",
        ])
    elif "Çok-fonksiyonlu" in top_type or "karma karakterli" in top_type:
        suggestions.extend([
            "🌟 Multi-domain regülatör protein (TP53-benzeri)",
            "🌟 Sinyal iletimi (kinaz/fosfataz)",
            "🌟 Yapısal scaffold protein",
            "🌟 Şaperon veya katlayıcı",
            "💡 Kesin tanı için BLAST + Pfam şart",
        ])

    # Boyut bazlı
    if n < 50:
        suggestions.append("⚠️ Çok kısa — peptid hormon veya inhibitör olabilir")
    elif n > 1000:
        suggestions.append("📏 Çok büyük — multi-domain protein (titin-benzeri)")

    return suggestions[:5] if suggestions else ["Spesifik fonksiyon tahmini yapılamadı"]


# ══════════════════════════════════════════════════════════════════════════
# 5. KATMAN: DOĞRULAMA ÖNERİLERİ
# ══════════════════════════════════════════════════════════════════════════

def get_validation_steps(orf, type_predictions) -> List[str]:
    """Bu protein için sıradaki bilim adımları."""
    steps = [
        "🔬 **NCBI BLAST** ile homolog ara (en hızlı doğrulama)",
        "📊 **Pfam/InterPro** ile domain analizi",
    ]

    if not type_predictions:
        return steps

    top_type = type_predictions[0][0]

    if "Membran" in top_type:
        steps.extend([
            "🧪 **TMHMM** veya **Phobius** ile transmembran segment tespiti",
            "📐 **DeepTMHMM** ile topoloji tahmini",
        ])
    elif "DNA/RNA" in top_type or "Histon" in top_type:
        steps.extend([
            "🧬 **NLS Mapper** ile çekirdek lokalizasyon sinyali kontrolü",
            "🔍 **JASPAR** ile DNA bağlama motifi araştırması",
        ])
    elif "Disülfit" in top_type or "Antimikrobiyal" in top_type:
        steps.extend([
            "🧪 **SignalP** ile sinyal peptidi tespiti",
            "💊 **DiANNA** ile disülfit bağ tahmini",
        ])
    elif "İntrinsik düzensiz" in top_type:
        steps.extend([
            "🌀 **PONDR/IUPred** ile düzensizlik analizi",
            "🔬 **MoRFchibi** ile MoRF (kısa molecular recognition feature) tespiti",
        ])

    # Genel
    steps.extend([
        "🧬 **AlphaFold** ile 3D yapı tahmini",
        "📈 **PSORT** veya **DeepLoc** ile lokalizasyon doğrulama",
    ])

    return steps[:6]


# ══════════════════════════════════════════════════════════════════════════
# ANA YORUM ÜRETİCİ
# ══════════════════════════════════════════════════════════════════════════

def interpret_orf(orf) -> str:
    """
    Bir ORF için tam 5 katmanlı akıllı yorum üretir.

    Args:
        orf: RepeatRecord (ORF tipinde)

    Returns:
        Türkçe formatlanmış yorum metni
    """
    if not orf or not orf.protein_seq:
        return "ORF verisi yok."

    lines = []

    # ── BAŞLIK ───────────────────────────────────────────────────────────
    lines.append("🔬  AKILLI PROTEİN ANALİZİ")
    lines.append("═" * 55)
    lines.append("")

    # Temel bilgi
    lines.append(f"📏 Uzunluk: {orf.protein_length} AA  •  "
                 f"💪 MW: {orf.mol_weight:,.0f} Da  •  "
                 f"⚡ pI: {orf.pI:.2f}  •  "
                 f"💧 GRAVY: {orf.gravy:+.3f}")
    lines.append("")

    # ── 1. KATMAN: PROTEİN TİPİ ──────────────────────────────────────────
    lines.append("━" * 55)
    lines.append("🧪  1. PROTEİN TİPİ TAHMİNİ")
    lines.append("━" * 55)

    type_predictions = predict_protein_type(orf)
    if type_predictions:
        for i, (name, prob, reasons) in enumerate(type_predictions, 1):
            badge = "✅" if i == 1 else "🔸"
            lines.append(f"\n{badge} **{name}**  (olasılık: %{prob*100:.0f})")
            for r in reasons[:3]:
                lines.append(f"   • {r}")
    else:
        lines.append("\n   Belirgin bir tipi olmayan generic protein.")
    lines.append("")

    # ── 2. KATMAN: HASTALIK RİSKİ ────────────────────────────────────────
    lines.append("━" * 55)
    lines.append("🩺  2. HASTALIK RİSKİ TARAMASI")
    lines.append("━" * 55)

    risks = screen_disease_risk(orf)
    for level, title, desc in risks:
        lines.append(f"\n{level}  {title}")
        lines.append(f"   {desc}")
    lines.append("")

    # ── 3. KATMAN: LOKALİZASYON ──────────────────────────────────────────
    lines.append("━" * 55)
    lines.append("🏠  3. LOKALİZASYON TAHMİNİ")
    lines.append("━" * 55)

    location, prob, reasons = predict_localization(orf)
    lines.append(f"\n📍 **{location}**  (güven: %{prob*100:.0f})")
    for r in reasons[:3]:
        lines.append(f"   • {r}")
    lines.append("")

    # ── 4. KATMAN: FONKSİYONEL SINIF ─────────────────────────────────────
    lines.append("━" * 55)
    lines.append("🎯  4. OLASI FONKSİYONLAR")
    lines.append("━" * 55)
    lines.append("")

    functions = predict_function(orf, type_predictions, [location])
    for fn in functions:
        lines.append(f"   {fn}")
    lines.append("")

    # ── 5. KATMAN: DOĞRULAMA ─────────────────────────────────────────────
    lines.append("━" * 55)
    lines.append("✅  5. DOĞRULAMA ÖNERİLERİ")
    lines.append("━" * 55)
    lines.append("")

    steps = get_validation_steps(orf, type_predictions)
    for step in steps:
        lines.append(f"   {step}")
    lines.append("")

    # ── KAPANIŞ NOTU ─────────────────────────────────────────────────────
    lines.append("━" * 55)
    lines.append("💡 NOT: Bu yorumlar AA kompozisyonu, pI ve GRAVY skoruna")
    lines.append("   dayalı ön-tahminlerdir. Kesin tanı için BLAST + Pfam")
    lines.append("   + deneysel doğrulama gereklidir.")
    lines.append("━" * 55)

    return "\n".join(lines)
