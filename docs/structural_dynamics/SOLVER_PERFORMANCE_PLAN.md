# Çözücü başarım planı

## Ne ölçülür

Hızlanma ancak **aynı doğrulukta** karşılaştırılır: geriye dönük hata ve bulunan mod sayısı aynı satırda durur. Her satırda: eleman ve ağ, serbestlik sayısı, matristeki sıfır olmayanlar, çözücü, tolerans, artık, yineleme ve çözüm sayısı, çarpanlama ve çözüm süresi, en yüksek bellek, iş parçacığı, işlemci.

| Problem | Boylar | Yöntemler |
|:---|:---|:---|
| en düşük 10–30 mod, 3-B konsol blok | 3 · 10³ – 3 · 10⁵ | ötelenmiş Lanczos (tek vektör, blok), altuzay yinelemesi, LOBPCG (çok ızgaralı önkoşul), Jacobi–Davidson |
| bir bantta bütün modlar | 10⁴ – 10⁵ | dilimleme ve sayım |
| karesel problem | 10³ – 5 · 10⁴ | doğrusallaştırılmış Arnoldi |
| FRF, 200 frekans | 10⁴ – 10⁵ | her frekansta çarpanlama, modal + artık, indirgenmiş taban |

## Bu ortamın sınırı

2 çekirdek (Intel Xeon 2,1 GHz), 7 GB bellek, GPU yok. Doğrudan çarpanlamada 3-B sınır, önceki programın ölçümüyle, yaklaşık 2,5 · 10⁵ serbestlik (6 GB). 500 000 ve 1 000 000 serbestlik hedefleri burada yalnız matrissiz yolla denenebilir; ölçülemeyen boy için sayı verilmez.

## Karar kuralı

Bir yöntem üretime ancak bir problem sınıfında, aynı doğrulukta, süre ya da bellekte en az 1,5 kat kazandırıyorsa girer. Kazandırmayan yöntem karşılaştırma tablosunda kalır, koda girmez.
