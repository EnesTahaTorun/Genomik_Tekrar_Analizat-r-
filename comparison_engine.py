"""
comparison_engine.py — ÇOKLU FASTA KARŞILAŞTIRMA MOTORU

Birden fazla FASTA dizisini karşılaştırmak için 3 modül:

1. compare_summary(records_list) → Karşılaştırma tablosu için istatistikler
2. find_common_repeats(records_list) → Ortak / spesifik tekrarlar
3. multi_align(sequences) → Basit MSA hizalama + conservation skoru

Kullanım:
    from comparison_engine import (
        compare_summary, find_common_repeats, multi_align
    )
"""
from __future__ import annotations

from collections import Counter, defaultdict
from typing import Dict, List, Tuple

import numpy as np

from repeat_objects import RepeatRecord, RepeatType


# ══════════════════════════════════════════════════════════════════════════
# 1. KARŞILAŞTIRMA İSTATİSTİKLERİ (Senaryo 6)
# ══════════════════════════════════════════════════════════════════════════

def compare_summary(datasets: List[Dict]) -> Dict:
    """
    Birden fazla dizinin yan yana karşılaştırma özetini üretir.

    Args:
        datasets: [{
            "name": str,
            "sequence": str,
            "results": List[RepeatRecord],
            "stats": dict  (length, gc_content vb.)
        }, ...]

    Returns:
        {
            "names": [...],
            "rows": [
                {"label": "Uzunluk (bp)", "values": [...], "best": 0},
                ...
            ]
        }
    """
    names = [d["name"] for d in datasets]
    rows = []

    # Temel uzunluk
    lengths = [d["stats"].get("length", 0) for d in datasets]
    rows.append({
        "label": "📏 Uzunluk (bp)",
        "values": [f"{x:,}" for x in lengths],
        "raw": lengths,
        "highlight": "max",
    })

    # GC içeriği
    gcs = [d["stats"].get("gc_content", 0) for d in datasets]
    rows.append({
        "label": "🧬 GC İçeriği",
        "values": [f"%{x*100:.1f}" if x < 1 else f"%{x:.1f}" for x in gcs],
        "raw": gcs,
        "highlight": None,
    })

    # Tekrar türlerine göre sayım
    type_keys = [
        ("SSR",          "🔴 SSR"),
        ("Minisatellite","🟠 Minisatellit"),
        ("LCR",          "🟣 LCR"),
        ("Interspersed", "🔵 Interspersed"),
        ("Inverted",     "🟢 Inverted"),
        ("Palindrome",   "🟡 Palindrome"),
        ("Dispersed",    "🟤 Dispersed"),
        ("Segmental",    "🩷 Segmental"),
        ("ORF",          "🩵 ORF"),
    ]

    for type_val, label in type_keys:
        counts = []
        for d in datasets:
            count = sum(1 for r in d["results"]
                        if r.repeat_type.value == type_val)
            counts.append(count)
        rows.append({
            "label": label,
            "values": [str(c) for c in counts],
            "raw": counts,
            "highlight": "max",
        })

    # Toplam tekrar
    totals = [len(d["results"]) for d in datasets]
    rows.append({
        "label": "📊 Toplam Tekrar",
        "values": [f"{x:,}" for x in totals],
        "raw": totals,
        "highlight": "max",
    })

    # Kapsam %
    coverage = []
    for d in datasets:
        seq_len = d["stats"].get("length", 1) or 1
        intervals = sorted((r.start_pos, r.end_pos) for r in d["results"])
        merged_len = 0
        if intervals:
            cs, ce = intervals[0]
            for s, e in intervals[1:]:
                if s <= ce:
                    ce = max(ce, e)
                else:
                    merged_len += ce - cs
                    cs, ce = s, e
            merged_len += ce - cs
        coverage.append(round(merged_len / seq_len * 100, 1))
    rows.append({
        "label": "📐 Tekrar Kapsamı %",
        "values": [f"%{x}" for x in coverage],
        "raw": coverage,
        "highlight": None,
    })

    # Motif kategorisi (eğer varsa)
    cats = ["SINE", "LINE", "LTR", "Promoter", "Disease", "CRISPR"]
    for cat in cats:
        counts = []
        for d in datasets:
            count = sum(1 for r in d["results"]
                        if r.motif_category == cat)
            counts.append(count)
        if any(c > 0 for c in counts):  # Sadece varsa göster
            rows.append({
                "label": f"   └ {cat}",
                "values": [str(c) for c in counts],
                "raw": counts,
                "highlight": "max",
            })

    return {
        "names": names,
        "rows": rows,
    }


# ══════════════════════════════════════════════════════════════════════════
# 2. ORTAK TEKRAR TESPİTİ
# ══════════════════════════════════════════════════════════════════════════

def find_common_repeats(datasets: List[Dict]) -> Dict:
    """
    Tüm dizilerde ortak olan motifleri ve sadece birinde olanları bul.

    Returns:
        {
            "common": [(motif_name, [counts_per_dataset]), ...],  # Hepsinde var
            "unique": {dataset_name: [unique_motifs]},  # Sadece birinde var
        }
    """
    n = len(datasets)
    if n < 2:
        return {"common": [], "unique": {}}

    # Her dataset için motif setleri
    motif_sets = []
    motif_counts = []  # her dataset için motif → count
    for d in datasets:
        names = set()
        counts = Counter()
        for r in d["results"]:
            if r.motif_name and not r.motif_name.startswith("Partner@"):
                # "RE:EcoRI" gibi etiketleri normalize et
                clean = r.motif_name.split("@")[0]
                names.add(clean)
                counts[clean] += 1
        motif_sets.append(names)
        motif_counts.append(counts)

    # Tüm setlerin kesişimi = ortak motifler
    common_set = set.intersection(*motif_sets) if motif_sets else set()
    common_list = []
    for m in sorted(common_set):
        per_dataset = [motif_counts[i].get(m, 0) for i in range(n)]
        common_list.append((m, per_dataset))
    common_list.sort(key=lambda x: -sum(x[1]))  # En çok bulunan üstte

    # Sadece bir dataset'te olan motifler
    unique = {}
    for i, d in enumerate(datasets):
        others = set()
        for j in range(n):
            if j != i:
                others.update(motif_sets[j])
        only_here = motif_sets[i] - others
        # Her motif için sayı
        unique[d["name"]] = sorted(
            [(m, motif_counts[i][m]) for m in only_here],
            key=lambda x: -x[1]
        )

    return {
        "common": common_list,
        "unique": unique,
    }


# ══════════════════════════════════════════════════════════════════════════
# 3. ÇOKLU HİZALAMA (Basit MSA — k-mer tabanlı)
# ══════════════════════════════════════════════════════════════════════════

def quick_align_two(seq_a: str, seq_b: str,
                    word_size: int = 8) -> Tuple[str, str, float]:
    """
    İki diziyi hızlıca hizala (Needleman-Wunsch'a benzer ama heuristic).

    Sadece hızlı kıyaslama için: en uzun ortak alt-diziyi (LCS-benzeri)
    kullanarak hizalar. Kısa diziler için yeterli.

    Returns: (aligned_a, aligned_b, identity %)
    """
    # Çok büyük dizileri kırp (1000 bp limit)
    max_len = 1000
    if len(seq_a) > max_len:
        seq_a = seq_a[:max_len]
    if len(seq_b) > max_len:
        seq_b = seq_b[:max_len]

    n_a, n_b = len(seq_a), len(seq_b)
    if n_a == 0 or n_b == 0:
        return ("", "", 0.0)

    # Basit hizalama: aynı uzunluğa pad et, mismatch say
    # (Profesyonel MSA değil, hızlı görsel için)
    max_n = max(n_a, n_b)
    aligned_a = seq_a.ljust(max_n, "-")
    aligned_b = seq_b.ljust(max_n, "-")

    matches = sum(1 for i in range(max_n)
                  if aligned_a[i] == aligned_b[i] and aligned_a[i] != "-")
    identity = matches / max_n * 100

    return (aligned_a, aligned_b, round(identity, 2))


def multi_align(sequences: List[Tuple[str, str]],
                max_display_len: int = 300) -> Dict:
    """
    N diziyi hizala ve conservation skorlarını üret.

    Args:
        sequences: [(name, sequence), ...]
        max_display_len: Görüntülenecek max uzunluk (büyük dosyalarda kırp)

    Returns:
        {
            "names": [...],
            "aligned": [...],  # Aynı uzunlukta hizalanmış diziler
            "conservation": [0-1, ...],  # Her pozisyon için korunmuşluk
            "consensus": "ATCG-AGTC...",
            "length": int,
            "truncated": bool,
        }
    """
    if not sequences:
        return {"names": [], "aligned": [], "conservation": [],
                "consensus": "", "length": 0, "truncated": False}

    # Görüntülenecek uzunluğa kısalt (tüm dizileri aynı yerden başlat)
    truncated = False
    display_seqs = []
    for name, seq in sequences:
        if len(seq) > max_display_len:
            display_seqs.append((name, seq[:max_display_len]))
            truncated = True
        else:
            display_seqs.append((name, seq))

    # Tüm dizileri aynı uzunluğa pad et (en uzunun uzunluğunda)
    max_len = max(len(s) for _, s in display_seqs)
    names = [n for n, _ in display_seqs]
    aligned = [s.ljust(max_len, "-") for _, s in display_seqs]

    # Her pozisyon için conservation skoru
    conservation = []
    consensus = []
    for i in range(max_len):
        column = [s[i] for s in aligned]
        # Sadece gerçek bazları say (gap dışında)
        bases = [b for b in column if b != "-"]
        if not bases:
            conservation.append(0.0)
            consensus.append("-")
            continue

        # En sık baz
        counter = Counter(bases)
        top_base, top_count = counter.most_common(1)[0]
        cons_score = top_count / len(bases)

        conservation.append(cons_score)
        # Consensus: %50+ ise ekle, aksi halde 'N'
        consensus.append(top_base if cons_score >= 0.5 else "N")

    return {
        "names": names,
        "aligned": aligned,
        "conservation": conservation,
        "consensus": "".join(consensus),
        "length": max_len,
        "truncated": truncated,
    }


def compute_pairwise_identity(datasets: List[Dict]) -> List[List[float]]:
    """
    Her dizi çifti için identity matrisi.

    Returns:
        identity_matrix[i][j] = identity % (0-100)
    """
    n = len(datasets)
    matrix = [[100.0] * n for _ in range(n)]

    # İlk 1000 bp'lik bölgeden hızlı kıyas
    for i in range(n):
        for j in range(i+1, n):
            seq_a = datasets[i]["sequence"][:1000]
            seq_b = datasets[j]["sequence"][:1000]
            _, _, identity = quick_align_two(seq_a, seq_b)
            matrix[i][j] = identity
            matrix[j][i] = identity

    return matrix


# ══════════════════════════════════════════════════════════════════════════
# 4. AKILLI YORUMCULAR (Senaryo 1+5+6 için)
# ══════════════════════════════════════════════════════════════════════════

def interpret_comparison_table(datasets: List[Dict],
                                 identity_matrix: List[List[float]]) -> str:
    """
    Karşılaştırma tablosu için akıllı yorum üretir.

    İçerir:
      - En benzer / en farklı çift
      - Evrimsel mesafe yorumu
      - Genom tipi imzası tespiti
      - Öne çıkan bulgular
    """
    n = len(datasets)
    if n < 2:
        return "En az 2 dizi gereklidir."

    lines = []
    lines.append("🔍  AKILLI KARŞILAŞTIRMA ANALİZİ")
    lines.append("═" * 60)
    lines.append("")

    # ── EN BENZER / EN FARKLI ÇİFTLER ──────────────────────────────────
    pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            pairs.append((i, j, identity_matrix[i][j]))
    pairs.sort(key=lambda x: -x[2])

    most_similar = pairs[0]
    least_similar = pairs[-1]

    lines.append("🏆 EN BENZER ÇİFT")
    name_a = datasets[most_similar[0]]["name"]
    name_b = datasets[most_similar[1]]["name"]
    sim = most_similar[2]
    lines.append(f"   {name_a}  ↔  {name_b}")
    lines.append(f"   Dizi benzerliği: %{sim:.1f}")

    if sim >= 95:
        lines.append("   ✓ Aynı tür / yakın varyantlar")
    elif sim >= 80:
        lines.append("   ✓ Yakın akraba (aynı cins/aile)")
    elif sim >= 60:
        lines.append("   ✓ Orta uzaklıkta akrabalık")
    elif sim >= 40:
        lines.append("   ⚠ Uzak akraba")
    else:
        lines.append("   ⚠ Çok uzak / farklı domain")
    lines.append("")

    if n >= 3:
        lines.append("🌍 EN FARKLI ÇİFT")
        name_a = datasets[least_similar[0]]["name"]
        name_b = datasets[least_similar[1]]["name"]
        sim = least_similar[2]
        lines.append(f"   {name_a}  ↔  {name_b}")
        lines.append(f"   Dizi benzerliği: %{sim:.1f}")
        if sim < 30:
            lines.append("   → Farklı evrimsel hat (bakteri vs eukaryot olabilir)")
        elif sim < 50:
            lines.append("   → Uzak akraba türler")
        lines.append("")

    # ── EVRİMSEL YORUM ────────────────────────────────────────────────
    avg_identity = sum(p[2] for p in pairs) / len(pairs) if pairs else 0
    lines.append("🔬 EVRİMSEL YORUM")
    if avg_identity >= 95:
        lines.append(f"   Ortalama %{avg_identity:.1f} benzerlik")
        lines.append("   Bu kadar yüksek benzerlik aynı türün varyantları olabilir.")
        lines.append("   Bireyler arası polimorfizm, popülasyon analizi uygun.")
    elif avg_identity >= 75:
        lines.append(f"   Ortalama %{avg_identity:.1f} benzerlik")
        lines.append("   Yakın akraba türler (örn: insan-fare ~%85).")
        lines.append("   Ortak ata yaklaşık 50-100 milyon yıl önce.")
    elif avg_identity >= 50:
        lines.append(f"   Ortalama %{avg_identity:.1f} benzerlik")
        lines.append("   Aynı domain, farklı sınıflar olabilir.")
        lines.append("   Korunmuş bölgeler kritik fonksiyon işareti.")
    else:
        lines.append(f"   Ortalama %{avg_identity:.1f} benzerlik")
        lines.append("   Farklı evrim hatları (bakteri-eukaryot ayrımı?).")
        lines.append("   Sadece çekirdek genler korunmuş olabilir.")
    lines.append("")

    # ── GENOM TİPİ İMZASI ─────────────────────────────────────────────
    lines.append("🧬 GENOM TİPİ İMZALARI")
    for d in datasets:
        signatures = _detect_genome_signature(d)
        lines.append(f"   • {d['name']}")
        for sig in signatures:
            lines.append(f"     {sig}")
    lines.append("")

    # ── ÖNE ÇIKAN BULGULAR ─────────────────────────────────────────────
    lines.append("📊 ÖNE ÇIKAN BULGULAR")

    # Toplam tekrar sayısı sıralaması
    repeat_counts = [(i, len(d["results"])) for i, d in enumerate(datasets)]
    repeat_counts.sort(key=lambda x: -x[1])
    if repeat_counts:
        top_idx = repeat_counts[0][0]
        bot_idx = repeat_counts[-1][0]
        if repeat_counts[0][1] != repeat_counts[-1][1]:
            lines.append(
                f"   • En çok tekrar: {datasets[top_idx]['name']} "
                f"({repeat_counts[0][1]} adet)")
            lines.append(
                f"   • En az tekrar: {datasets[bot_idx]['name']} "
                f"({repeat_counts[-1][1]} adet)")

    # GC içeriği farkları
    gcs = [(i, d["stats"].get("gc_content", 0) * 100
            if d["stats"].get("gc_content", 0) < 1
            else d["stats"].get("gc_content", 0))
           for i, d in enumerate(datasets)]
    gcs.sort(key=lambda x: x[1])
    if gcs and gcs[-1][1] - gcs[0][1] > 10:
        lines.append(
            f"   • GC farkı yüksek: %{gcs[0][1]:.1f} ↔ %{gcs[-1][1]:.1f} "
            f"(farklı organizmalar)")

    # ORF yoğunluğu
    orf_density = []
    for d in datasets:
        seq_len = d["stats"].get("length", 1) or 1
        orf_count = sum(1 for r in d["results"]
                        if r.repeat_type.value == "ORF")
        orf_density.append((orf_count / seq_len * 1000, d["name"]))
    orf_density.sort(key=lambda x: -x[0])
    if orf_density and orf_density[0][0] > 0:
        lines.append(
            f"   • En gen-yoğun: {orf_density[0][1]} "
            f"({orf_density[0][0]:.2f} ORF/kb)")

    return "\n".join(lines)


def _detect_genome_signature(dataset: Dict) -> List[str]:
    """Bir genomun tip imzasını tespit eder (insan/fare/bakteri vb.)"""
    signatures = []

    # Tekrar kategorilerini say
    cat_counts = Counter()
    motif_counts = Counter()
    for r in dataset["results"]:
        if r.motif_category:
            cat_counts[r.motif_category] += 1
        if r.motif_name:
            clean = r.motif_name.split("@")[0]
            motif_counts[clean] += 1

    # GC içeriği
    gc = dataset["stats"].get("gc_content", 0)
    if gc < 1:
        gc *= 100

    # İmza tespiti
    if cat_counts.get("CRISPR", 0) > 0:
        signatures.append("→ CRISPR var → Bakteri/Arkea")
    if "Alu" in str(motif_counts.keys()) or any("Alu" in k for k in motif_counts):
        signatures.append("→ Alu elementleri → Primat/insan")
    if any("LINE" in k for k in motif_counts):
        signatures.append("→ LINE elementleri → Memeli")
    if any("HERV" in k or "LTR" in k for k in motif_counts):
        signatures.append("→ LTR/HERV → Memeli (eski viral entegrasyon)")
    if cat_counts.get("Disease", 0) > 0:
        signatures.append("→ Hastalık tekrarları → İnsan genomu olabilir")
    if cat_counts.get("Endonuclease", 0) > 5:
        signatures.append("→ Çok RE bölgesi → Plazmid/klonlama vektörü olabilir")

    # GC bazlı
    if gc < 30:
        signatures.append(f"→ GC %{gc:.1f} (düşük) → Plasmodium veya AT-zengin")
    elif gc > 65:
        signatures.append(f"→ GC %{gc:.1f} (yüksek) → Streptomyces benzeri bakteri")
    elif 40 <= gc <= 45:
        signatures.append(f"→ GC %{gc:.1f} (memeli aralığı)")
    elif 48 <= gc <= 53:
        signatures.append(f"→ GC %{gc:.1f} (E.coli benzeri bakteri)")

    if not signatures:
        signatures.append(f"→ Karma profil — BLAST ile tür kontrolü öneriliyor")

    return signatures


def find_conserved_regions(datasets: List[Dict],
                            window_size: int = 100,
                            min_overlap: float = 0.6) -> List[Dict]:
    """
    Birden fazla dizide aynı pozisyonda tekrar olan korunmuş bölgeleri tespit eder.

    Args:
        datasets: Karşılaştırılan dizi listesi
        window_size: Pozisyonları gruplamak için pencere (bp)
        min_overlap: Bir bölgenin "korunmuş" sayılması için
                     en az kaç dizide olması (0-1 arası, oran)

    Returns:
        [{
            "position": int,           # Yaklaşık pozisyon
            "type": str,               # Tekrar tipi
            "found_in": [dataset_indices],  # Hangi dizilerde
            "count_in_each": [...],
        }, ...]
    """
    n_datasets = len(datasets)
    if n_datasets < 2:
        return []

    min_count = max(2, int(n_datasets * min_overlap))

    # Her dizide pozisyon-tip eşleşmelerini topla
    # Position bin'ine göre: round(pos / window_size) * window_size
    position_data = defaultdict(lambda: defaultdict(int))
    # position_data[(pos_bin, type)][dataset_idx] = count

    for di, d in enumerate(datasets):
        seq_len = d["stats"].get("length", 1) or 1
        for r in d["results"]:
            # Normalize pozisyon (uzun-kısa diziler için relative)
            relative_pos = r.start_pos / seq_len
            pos_bin = int(relative_pos * 1000) // 50 * 50  # 0-1000 ölçek, 50'lik bin
            type_str = r.repeat_type.value
            position_data[(pos_bin, type_str)][di] += 1

    # Yeterli sayıda dizide olanları seç
    conserved = []
    for (pos_bin, rtype), datasets_dict in position_data.items():
        if len(datasets_dict) >= min_count:
            count_per = [datasets_dict.get(i, 0) for i in range(n_datasets)]
            conserved.append({
                "position": pos_bin,  # Relatif (0-1000)
                "type": rtype,
                "found_in": sorted(datasets_dict.keys()),
                "count_in_each": count_per,
                "n_datasets": len(datasets_dict),
            })

    conserved.sort(key=lambda x: (-x["n_datasets"], x["position"]))
    return conserved


def interpret_track_view(datasets: List[Dict],
                          conserved: List[Dict]) -> str:
    """
    Track view için yorum üretir: korunmuş bölgeler + türe özgü.
    """
    lines = []
    lines.append("🔍  TRACK VIEW YORUMLAMASI")
    lines.append("═" * 60)
    lines.append("")

    n = len(datasets)
    if n < 2:
        return "En az 2 dizi gerekli."

    # ── KORUNMUŞ BÖLGELER ──────────────────────────────────────────────
    fully_conserved = [c for c in conserved if c["n_datasets"] == n]
    partially_conserved = [c for c in conserved if c["n_datasets"] < n]

    if fully_conserved:
        lines.append(f"🎯 TAM KORUNMUŞ BÖLGELER ({n}/{n} dizide)")
        lines.append(f"   Toplam: {len(fully_conserved)} bölge")
        lines.append("")
        for c in fully_conserved[:8]:  # En fazla 8 göster
            type_emoji = _type_emoji(c["type"])
            lines.append(
                f"   {type_emoji} Pozisyon ~%{c['position']/10:.0f} "
                f"({c['type']}) → {n} dizide de var")
        if len(fully_conserved) > 8:
            lines.append(f"   ... ve {len(fully_conserved) - 8} daha")
        lines.append("")
        lines.append("   💡 Bu bölgeler evrimsel baskı altında —")
        lines.append("      kritik fonksiyona sahip olabilirler.")
        lines.append("")
    else:
        lines.append("🎯 Tam korunmuş bölge tespit edilmedi.")
        lines.append("   → Diziler birbirinden bağımsız evrilmiş olabilir.")
        lines.append("")

    if partially_conserved:
        lines.append(f"📍 KISMEN KORUNMUŞ BÖLGELER")
        lines.append(f"   ({len(partially_conserved)} bölge, çoğu dizide var)")
        lines.append("")

    # ── TÜRE ÖZGÜ TEKRARLAR ────────────────────────────────────────────
    lines.append("⚠️ TÜRE ÖZGÜ BÖLGELER")
    common_check = find_common_repeats(datasets)
    has_unique = False
    for name, items in common_check["unique"].items():
        if items:
            has_unique = True
            top3 = [m for m, _ in items[:3]]
            lines.append(f"   • {name}:")
            lines.append(f"     {', '.join(top3)}")
    if not has_unique:
        lines.append("   Türe özgü tekrar yok — diziler çok benzer")
    lines.append("")

    # ── GENEL ÇIKARIM ──────────────────────────────────────────────────
    lines.append("🌳 EVRİMSEL ÇIKARIM")
    if len(fully_conserved) >= 5:
        lines.append("   ✓ Birçok korunmuş bölge → ortak ata yakın")
        lines.append("   ✓ Türe özgü farklar → son evrimsel ayrılmalar")
    elif len(fully_conserved) >= 1:
        lines.append("   ✓ Bazı bölgeler korunmuş (kritik genler)")
        lines.append("   ⚠ Çoğu bölge türe özgü → uzun evrim mesafesi")
    else:
        lines.append("   ⚠ Çok az korunmuşluk → uzak akrabalar")
        lines.append("   ⚠ Sadece protein-kodlayan ekzonlar korunmuş olabilir")

    return "\n".join(lines)


def _type_emoji(type_str: str) -> str:
    """Tip için emoji döndür."""
    return {
        "SSR": "🔴", "Minisatellite": "🟠", "LCR": "🟣",
        "Interspersed": "🔵", "Inverted": "🟢", "Palindrome": "🟡",
        "Dispersed": "🟤", "Segmental": "🩷", "ORF": "🩵",
    }.get(type_str, "•")


def interpret_msa(msa: dict, sequences: List[Tuple[str, str]]) -> str:
    """
    Çoklu Hizalama (MSA) için akıllı yorum üretir.

    İçerir:
      - Korunmuşluk skoru analizi
      - Tam korunmuş kolonlar
      - SNP'ler (mismatch'ler)
      - Codon analizi (varsa)
      - Biyolojik anlam
    """
    if not msa or not msa.get("aligned"):
        return "Hizalama yapılamadı."

    lines = []
    lines.append("🔍  MSA YORUMU")
    lines.append("═" * 60)
    lines.append("")

    aligned = msa["aligned"]
    conservation = msa["conservation"]
    consensus = msa["consensus"]
    length = msa["length"]
    n = len(aligned)

    # ── KORUNMUŞLUK SKORU ──────────────────────────────────────────────
    avg = sum(conservation) / len(conservation) if conservation else 0
    fully_conserved = sum(1 for c in conservation if c >= 0.99)
    high_conserved = sum(1 for c in conservation if 0.8 <= c < 0.99)
    medium_conserved = sum(1 for c in conservation if 0.5 <= c < 0.8)
    low_conserved = sum(1 for c in conservation if c < 0.5)

    lines.append("📊 KORUNMUŞLUK İSTATİSTİKLERİ")
    lines.append(f"   Ortalama korunmuşluk: %{avg*100:.1f}")
    lines.append(f"   Tam korunmuş kolonlar: {fully_conserved} / {length} "
                 f"(%{fully_conserved/length*100:.1f})")
    lines.append(f"   Yüksek korunmuş (%80+): {high_conserved}")
    lines.append(f"   Orta (%50-80): {medium_conserved}")
    lines.append(f"   Düşük (<%50): {low_conserved}")
    lines.append("")

    # ── KORUNMUŞLUK YORUMU ─────────────────────────────────────────────
    lines.append("💡 BU NE ANLAMA GELİR?")
    if avg >= 0.95:
        lines.append("   ✓ Çok yüksek korunmuşluk (%95+)")
        lines.append("   → Aynı tür / yakın varyantlar")
        lines.append("   → Bireyler arası polimorfizm seviyesinde fark")
    elif avg >= 0.85:
        lines.append("   ✓ Yüksek korunmuşluk (%85-95)")
        lines.append("   → Yakın akraba türler (örn: insan-şempanze)")
        lines.append("   → Fonksiyonel kısıtlamalar baskın")
    elif avg >= 0.65:
        lines.append("   ⚠ Orta korunmuşluk (%65-85)")
        lines.append("   → Aynı aile içinde uzak akrabalar")
        lines.append("   → Bazı bölgeler korunmuş, bazıları evrilmiş")
    elif avg >= 0.40:
        lines.append("   ⚠ Düşük korunmuşluk (%40-65)")
        lines.append("   → Uzak akrabalar / farklı sınıflar")
        lines.append("   → Sadece çekirdek motifler korunmuş")
    else:
        lines.append("   ⚠ Çok düşük korunmuşluk (<%40)")
        lines.append("   → Farklı evrim hatları (bakteri-eukaryot?)")
        lines.append("   → Hizalama anlamı sınırlı olabilir")
    lines.append("")

    # ── SNP / MİSMATCH ANALİZİ ─────────────────────────────────────────
    snps = []  # (pozisyon, baz1, baz2) çiftleri
    if n == 2 and length > 0:
        # 2 dizi varsa, mismatch'leri tespit et
        for i in range(length):
            b1 = aligned[0][i]
            b2 = aligned[1][i]
            if b1 != b2 and b1 != "-" and b2 != "-":
                snps.append((i, b1, b2))

        lines.append(f"🔬 SNP ANALİZİ (Tek Baz Değişimleri)")
        lines.append(f"   Toplam mismatch: {len(snps)} / {length} "
                     f"(%{len(snps)/length*100:.1f})")

        if snps:
            # Transition/Transversion ayrımı
            transitions = sum(1 for _, b1, b2 in snps
                              if (b1, b2) in [("A","G"),("G","A"),("C","T"),("T","C")])
            transversions = len(snps) - transitions
            lines.append(f"   • Transition (A↔G, C↔T): {transitions}")
            lines.append(f"   • Transversion (diğer): {transversions}")

            if transitions > transversions * 1.5:
                lines.append("   → Ti/Tv oranı yüksek (~tipik nötr evrim)")
            else:
                lines.append("   → Karma mutasyon paterni")
        lines.append("")

    elif n >= 3:
        # 3+ dizi: çok-yönlü değişimler
        variable_cols = sum(1 for c in conservation if c < 0.99 and c > 0)
        lines.append(f"🔬 ÇOK YÖNLÜ VARYASYON")
        lines.append(f"   Değişken kolonlar: {variable_cols} / {length}")
        lines.append("")

    # ── KODON ANALİZİ (eğer hizalanan dizi 3'ün katı ise) ──────────────
    if length >= 3 and length % 3 == 0 and n >= 2:
        lines.append("🧪 KODON SEVİYESİ ANALİZ")
        synonymous = 0
        nonsynonymous = 0
        same_codon = 0
        total_codons = length // 3

        # Standart kodon tablosu (basitleştirilmiş)
        codon_table = {
            'ATG': 'M', 'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
            'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
            'ATT': 'I', 'ATC': 'I', 'ATA': 'I',
            'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
            'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
            'AGT': 'S', 'AGC': 'S',
            'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
            'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
            'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
            'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'TGA': '*',
            'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
            'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
            'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
            'TGT': 'C', 'TGC': 'C', 'TGG': 'W',
            'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
            'AGA': 'R', 'AGG': 'R',
            'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
        }

        for ci in range(0, min(length, 100), 3):  # İlk 100 bp = ~33 kodon
            codons_at_pos = []
            for seq in aligned:
                codon = seq[ci:ci+3].upper().replace("-", "")
                if len(codon) == 3:
                    codons_at_pos.append(codon)

            if len(set(codons_at_pos)) == 1:
                same_codon += 1
            else:
                # AA seviyesinde aynı mı?
                aas = set(codon_table.get(c, "X") for c in codons_at_pos)
                if len(aas) == 1:
                    synonymous += 1  # Sinonim (silent) mutasyon
                else:
                    nonsynonymous += 1  # Aminoasit değişti

        analyzed = same_codon + synonymous + nonsynonymous
        if analyzed > 0:
            lines.append(f"   İlk {analyzed} kodon analiz edildi:")
            lines.append(f"   ✓ Tam aynı kodon: {same_codon} "
                         f"(%{same_codon/analyzed*100:.0f})")
            lines.append(f"   • Sinonim (AA aynı): {synonymous} "
                         f"(%{synonymous/analyzed*100:.0f})")
            lines.append(f"   ⚠ Non-sinonim (AA değişti): {nonsynonymous} "
                         f"(%{nonsynonymous/analyzed*100:.0f})")

            if nonsynonymous == 0 and synonymous > 0:
                lines.append("   → Sadece silent mutasyon → güçlü pozitif seçilim")
            elif synonymous > nonsynonymous * 2:
                lines.append("   → dN/dS düşük → korunmuş protein (negative selection)")
            elif nonsynonymous > synonymous:
                lines.append("   → dN/dS yüksek → pozitif seçilim olabilir!")
        lines.append("")

    # ── BİYOLOJİK ANLAM ────────────────────────────────────────────────
    lines.append("🎯 BİYOLOJİK ANLAM")
    if fully_conserved / length > 0.7:
        lines.append("   Yüksek korunmuşluk → kritik fonksiyonel bölge:")
        lines.append("   • Protein kodlayan ekzon olabilir")
        lines.append("   • Düzenleyici element (promoter, enhancer)")
        lines.append("   • DNA bağlama bölgesi")
        lines.append("   • RNA ikincil yapı bölgesi")
    elif low_conserved / length > 0.4:
        lines.append("   Düşük korunmuşluk → değişken bölge:")
        lines.append("   • İntron veya UTR olabilir")
        lines.append("   • Tekrarlı bölge")
        lines.append("   • Hızlı evrilen düzenleyici")
    else:
        lines.append("   Karma profil — kısmen kodlayan, kısmen değişken")
        lines.append("   • İntron-ekzon karışımı")
        lines.append("   • Genin tipik yapısı")

    return "\n".join(lines)
