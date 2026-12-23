# 13 — HPC ve başarım planı

Bütün sayılar bu çalışmada ölçüldü: bir iş parçacığı, 2 çekirdekli kap, 8 GB bellek, GPU ve PARDISO yok, Python 3.13. Başka makineye taşınmaz. Boş hücre ölçülmedi demektir.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Serbestlik matrisi

| Yol | ~10⁴ | ~10⁵ | ~10⁶ |
|---|---|---|---|
| Izgara, doğrudan (varsayılan) | 11 253: 0,52 s, 0,7 GB | 103 155: 28,9–30,1 s, 2,9 GB | denenmedi: bellek yetmez |
| Izgara, doğrudan (`cholesky` seçeneği) | — | 103 155: 7,3 s | — |
| Izgara, çok ızgara (CPU) | 8 019: 1,7 s (ilk çağrı, kurulum dahil) | 56 355: 0,87 s, 11 iterasyon | 1 159 683: 30,1 s, 10 iterasyon, 1,6 GB |
| Izgara, gradyan | 0,02 s | 0,04 s | 1,5 s |
| Genel ağ H8, doğrusal | 11 253: toplama 0,21 s + çözüm 2,0 s | ~5·10⁴: 500 s sınırında **sonuç yok** | — |
| Genel ağ T10, doğrusal | 18 759: 0,38 s + 5,8 s | — | — |
| Genel ağ J2, iki adım, bugün | 8 019: 31–37 s | 38 475: 402,6 s, 1,9 GB | — |
| Aynısı, iki değişiklikle (P20) | 8 019: 1,8 s | 38 475: 19,7 s; 107 163: 103,6 s, 4,4 GB | — |
| FE², makro nokta başına | 156 mikro serbestlik: 19 ms | 9 380: 2,2 s | — |

Program 10⁴, 10⁵ ve 10⁶ istiyordu. 10⁶ yalnız düzenli ızgarada ve doğrusal problemde ölçülebildi. Genel ağda 10⁶'nın yolu WP17-T2'dir ve **bugün bir hedeftir, sonuç değil**.

## 2. Zaman nereye gidiyor?

J2, 38 475 serbestlik, bir Newton iterasyonu (parçalar P19'da 37 125 bilinmeyende ayrı ölçüldü):

| Parça | Bugün | İki değişiklikle |
|---|---:|---:|
| Eleman çarpımı | 9,5 s | 0,16 s |
| Çarpanlama | 12,7 s | 1,07 s |
| Geri yerine koyma | 0,10 s | 0,05 s |
| Seyrek toplama + kısıtlama | 0,07 s | 0,07 s |
| Malzeme | ~0,07 s | ~0,07 s |
| **Toplam** | **≈ 22,4 s** | **≈ 1,4 s** |

Tam koşuda ölçülen iterasyon başına süre 28,8 s ve 1,4 s; ilk sayıdaki fark, tabloda olmayan işlerden geliyor.

İki değişiklikten sonra malzeme payı %0,25'ten yaklaşık %5'e çıkar (J2). Hill48 ya da sonlu gerinim yasasında 50–100 kat pahalı olduğundan pay %70'i geçebilir. **O zaman** yığın halinde malzeme güncellemesi konuşulur; bugün değil.

## 3. On darboğazın ölçüm düzeni

| Darboğaz | Nasıl ölçülür | Bugünkü kayıt |
|---|---|---|
| Genel toplama | `Pattern.assemble` tek başına | P19 |
| Çarpanlama | `factor`, dolgu sayısı ve tepe bellek | P19 |
| Doğrusal olmayan iterasyon | adım başına sayı, hatalı adım sayısı | P04, P20 |
| Malzeme güncellemesi | 20 000 nokta, gerilme + teğet, üç koşunun en iyisi | P11 |
| Newton teğeti | eleman çarpımı tek başına | P11, P19 |
| Geçmiş saklama | nokta başına bayt | P19 |
| Gradyan | ileri çözümden ayrı saat | P11 |
| Ağ inceltme | `refine_uniform`, hücre başına | P19 |
| RVE çözümü | makro nokta başına ms, mikro serbestlikle | P07 |
| Son işlem | VTU yazma, ZZ göstergesi | P19 |

Kurallar: (i) aynı koşuda eski ve yeni kod birlikte ölçülür; yalnız oran karşılaştırılır. (ii) İş parçacığı sayısı, BLAS adı ve işlemci kayda girer. (iii) İlk çağrı ayrı satırdır. (iv) Tepe bellek ayrı süreçte ölçülür.

## 4. Basamaklar

| Basamak | İçerik | Kabul |
|---|---|---|
| H1 | WP11-T1, WP17-T5 | aynı çözüm; 3,8·10⁴'te en az 10 kat |
| H2 | WP17-T1: `bench` komutu | on satır, oran, geçmiş |
| H3 | simetrik olmayan yasalarda LU sırası; olay kaydı | P19'un ikinci yolu (3,5 s) |
| H4 | WP17-T2: genel ağda önkoşul (PyAMG ve iç içe GMG aynı üç problemde) | iterasyon ağdan bağımsız; 2·10⁵'ten sonra daha az bellek |
| H5 | WP17-T3: paralel RVE | sonuç çekirdek sayısından bağımsız |
| H6 | WP15-T3: checkpoint | bellek adım sayısıyla kök mertebesinde |
| H7 | GPU: yalnız H1–H4'ten sonra ve malzeme payı %30'u aşarsa | CI'da sınanabilir olması şart |
| H8 | MPI: yalnız tek düğümde 10⁶'nın sınırı ölçülürse | önce PETSc bağı |

## 5. Bellek

- Durum: J2 80, Chaboche 224, genelleştirilmiş Maxwell 216 bayt/nokta. 10⁶ noktada adım başına 0,1–0,2 GB; 200 adımlık adjoint checkpoint'siz 16–45 GB ister.
- Doğrudan çözüm: 107 163 serbestlikte 4,4 GB. 16 GB'lık bir makinede sınır kabaca 2–3·10⁵ (dolgu $n^{4/3}$ varsayımıyla; ölçülmedi).
- Çok ızgara: 1,16·10⁶'da 1,6 GB; bunun 0,6 GB'ı kitaplıkların kendisi.

## 6. Karma hassasiyet

GMG'de önkoşul float32 çalışabiliyor [R]. Doğrusal olmayan yolda önerilmiyor: Newton'un son adımları ve türev sınamaları float64 ister; kazanç da artık bellek değil iterasyon sayısıyla sınırlı.

## 7. İddia etmediklerimiz

- Başka bir kitaplıktan hızlı olduğumuz. Aynı problem ve hatayla karşılaştırma yapılmadı.
- PARDISO'lu ya da çok çekirdekli bir makinede aynı oranların çıkacağı. PARDISO genel ağın `spd` yolunda bugünkü LU'dan hızlı olabilir; `HistoryProblem` o yolu kullanmıyor.
- GPU yolunun bugün çalıştığı. CI'da koşmuyor: `NOT VERIFIED`.
