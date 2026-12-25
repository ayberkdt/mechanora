# Rapor: periyodik yapılarda dalgalar (DY20, WP11 ve Demonstrasyon D)

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY20_periodic_waves.md`. Örnek: `examples/research/phononic_cell2d.yaml`.

**1. Yeni problemler:** tekrarlayan bir hücrenin bant yapısı, grup hızı, boşlukları; verilen frekansta sönen dalgalar; frekansa bağlı etkin kütle; serbest yüzeyli şeritte kılavuzlanan dalgalar; bant boşluğu için hücre tasarımı, istenirse statik rijitlik alt sınırıyla.

**2. Artan güvenilirlik:** boşluk bütün dalga vektörleri için kanıtlanıyor. Yaygın yöntem (indirgenmiş bölgenin kenarında yürümek) iki simetrisiz hücrede %15,0 ve %3,7 boşluk gösteriyor; gerçekte biri en çok %1,24, diğeri hiç yok. Bu iki hücre 40 rastgele hücre arasından arandı; ne sıklıkta olduğunu göstermezler.

**3. Matematiksel katkı:** (a) hiçbir dalganın aşamayacağı grup hızı sınırı, eleman başına küçük özdeğer problemlerinden; fazın yayıldığı alan serbest olduğundan sınır sıkılaştırılabiliyor; düzgün ortamda dalgalar sınıra %100 erişiyor. (b) Boşluğun ikinci mertebeden kutu testleriyle kapatılması. İkisi de burada türetildi; **literatür taranmadı, yenilik iddiası yok**.

**4. Üretime giren:** `solvers/hermitian_modes`, `fem/bloch`, `optimization/band_gap`; `band_gap` yanıtı, `band_structure` adımı.

**5. Referans hatası:** düzgün ortam 2,7e-15 (düzlem ve uzay); katmanlı ortam ekstrapolasyonla 4,3e-7; Lamb dalgaları 16 elemanla en çok 6,9e-5; aktarım matrisleri 4,4e-13; sonlu sıra 6e-10; kütle içinde kütle zinciri 8e-14; homojenleştirme sınırına ikinci mertebeden yaklaşım.

**6. Başarısız testler:** 14 kontrolün 7'si ilk koşuda. Biri kayıtlı sınırı tutmadı (Lamb dalgaları 8 elemanla 1e-4 değil en çok 1,1e-3), biri sıfır frekansta yanlış konmuş sınırdı, beşi test düzeniydi. Demonstrasyon kayıtlı biçimiyle koşamadı ve değiştirildi: rijitlik istekleri ve referans, ilk koşular görüldükten **sonra** seçildi.

**7. Deneyle doğrulanan:** yok. Ölçülmüş bir bant boşluğuyla karşılaştırılmadı: **NOT VERIFIED**.

**8. Performans:** düzlemde bir kanıt 92–1580 özdeğer çözümü, 1–60 s; uzayda denenen tek hücre 4688 çözüm ve 4 dakika. Birinci mertebeden ilk yöntem aynı hücrede 4756 çözüm istiyordu, şimdiki 344.

**9. Bulunan hatalar:** yeni yazılan blok Lanczos, zaten altı basamak doğru olan başlangıç vektörlerini iyileştiremiyordu; tasarım döngüsünde ortaya çıktı, onarıldı, testi eklendi. Mevcut kodda hata yok.

**10. Makale potansiyeli:** kanıtlı boşluk ve hız sınırı, bir literatür taraması yenilik gösterirse kısa bir makaleye uygun: tanımı küçük, sonucu keskin, karşı örneği var. Tarama yapılmadan karar verilmemeli.

**11. Gösterilmeyen:** köşeden değen blokların yarıçaplı, üretilmiş hâli (ağda tek düğümlü mafsal); delikli tek malzemeli hücre tasarımı; boşluğun belli bir frekansa yerleştirilmesi; kademeli ve yönlü yapılar; sönümlü bantlar; üç boyutlu tasarım.

**12. Sonraki kritik iş:** kusura duyarlı göçme (WP09).

## Demonstrasyon D, sayılar

| İstenen rijitlik | Ulaşılan | Kütle | Kanıtlı göreli boşluk | 5 hücre sonrası hareket |
|---:|---:|---:|:---|---:|
| yok | 0,075 | 0,630 | 0,958–0,998 | 1,3e-5 |
| 0,15 | 0,148 | 0,802 | 0,869–0,909 | 3,2e-5 |
| 0,30 | 0,304 | 0,815 | 0,545–0,585 | 8,7e-4 |

İstek yokken tasarım kare bir bloktur; bunun için optimizasyon gerekmez. 0,30 istenince bloklar köşelerinden değer; kenar ortasından bağlı sekiz bloktan yeterince rijit olanların en iyisi en çok 0,352 boşluk veriyor.
