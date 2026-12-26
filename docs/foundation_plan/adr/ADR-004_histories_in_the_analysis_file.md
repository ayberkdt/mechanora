# ADR-004: Yük geçmişi analiz dosyasının bir bölümü, yeni bir dosya türü değil

Durum: kabul edildi, 26 Aralık 2026 (iş T02).

## Bağlam

Plan T02'de doğrusal olmayan parça hesabını `analyse` üzerinden istiyor. Depoda iki parça hazırdı ve birbirine bağlı değildi: `fem.mesh.history.HistoryProblem` (adım denetimi, geri alma, yasalar) yalnız düğüm yer değiştirmesi ve düğüm kuvveti biliyordu; `fem.mesh.model.ElasticModel` mesnet, bağ, cıvata, basınç, sıcaklık ve raporu biliyor ama yalnız doğrusal çözüyordu. Tasarım dosyalarında ayrıca `analysis: {type: history}` var (topoloji optimizasyonu, düzlem, Norton ve Maxwell); onun `loads[].time` biçimleri `ramp`, `hold`, `table`.

## Karar

- **Aynı dosya, bir bölüm fazla.** `history` bölümü olmayan dosyada hiçbir şey değişmez: aynı anahtarlar, aynı sayılar. Bölüm varsa yük durumlarının yerini `history.report` içindeki adlı zamanlar alır; sonuçlar, sınırlar, kesitler, rapor aynı kodu kullanır. Bunun için `HistorySolution`, `ModelSolution` sözleşmesini doldurur: durum adı = yük durumu adı.
- **Yasa malzemenin altında**: `material: {E, nu, yield, law: {type: j2, …}}`. `yield` zaten vardı ve aynı anlamda; yasa oradan akar. Kauçuk yasalarının rijitliği yasadadır, E ve ν verilirse dosya reddedilir.
- **Zaman biçimleri aynı**: `ramp`, `hold`, `table`. İkinci bir sözlük yok.
- **`HistoryProblem` genişletildi, yenisi yazılmadı**: genel koşul u = T z + u₀, düğüme ait olmayan bilinmeyenler, sabit ek rijitlik (yaylar), yüzeyle dönen basınç ve teğeti, ısıl serbest şekil değiştirme, eksenel simetri. Eski yol (seçilen serbestlikler) bit bit aynı: yirmi geçmişin yer değiştirme, gerilme, tepki ve yineleme sayıları önce ve sonra aynı özet.
- **Bağlayıcı tek**: `fem.mesh.part_history.PartHistory`. Bir model ve yasalar alır, geçmişi yürütür.
- **Yakınsamayan adım**: küçültülür; en küçük adımda da olmuyorsa geçmiş orada biter. Sonraki zamanlar için başka bir hesap (elastik, statik) yapılmaz; o zamana ait sınırlar `UNVERIFIED`, dosyanın çıkış kodu 1.

## Dosyada olmayan ve reddedilen birleşimler

`history` ile `combinations`, `solve.error`, `solve.method: iterative`, `modes`. `large: true` ile cıvata, referans noktası, eğri yüzde makara, dönme, sıcaklık, eksenel simetri, `chaboche`, kesit ve çizgi sonuçları. Hepsi dosyadaki yeriyle söylenir. Temas bu dosyada zaten yok.

## Uyumluluk

- Şema sürümü değişmedi: yalnız isteğe bağlı anahtarlar eklendi (`history`, `material.law`, sonuç ve sınırda `strain`).
- Eski sürüm yeni dosyayı bilinmeyen anahtar diye reddeder; sessizce doğrusal çözmez.
- `law` verilip `history` verilmeyen dosya reddedilir: doğrusal hesap yasayı sessizce görmezden gelmesin.
- Denetim: depodaki on iki eski örnek dosya önceki sürümle aynı sayıları verir ([FD_T02](../../foundations/prereg/FD_T02_nonlinear_parts.md), NH14).
