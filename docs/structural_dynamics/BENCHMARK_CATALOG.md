# Karşılaştırma problemleri

Referans türleri [protokolde](VALIDATION_PROTOCOL.md). Durum sütunu dilimin kendi kaydına bağlanır; burada sayı yinelenmez.

| No | Problem | Karşılaştırılan | Referans | Tür | Dilim |
|:---|:---|:---|:---|:---:|:---|
| DB01 | Kutu, küre, silindir, koni, dörtyüzlü, torus | kütle, merkez, atalet tensörü | kapalı biçim | R1 | DY1 |
| DB02 | 10⁶ boy uzağa kaydırılmış cisim | aynı atalet | kaymayan cisim | R4 | DY1 |
| DB03 | Serbest dönen katı cisim (üç farklı moment) | açısal hız, yönelim | Jacobi eliptik fonksiyonları; Montgomery açısı | R1, R2 | DY2 |
| DB04 | Ortanca eksen çevresinde dönüş | büyüme hızı | kapalı biçim | R1 | DY2 |
| DB05 | Serbest uçan esnek blok | doğrusal ve açısal momentum | kapalı biçim, korunum | R1, R4 | DY3 |
| DB06 | Küp ve kare plaka: üçlü ve ikili özdeğerler | hiçbir kopya eksik değil | yoğun çözüm | R2 | DY4 |
| DB07 | Whipple bisikleti, v = 0…10 m/s | karmaşık özdeğerler, 14 basamak | Meijaard ve ark. 2007, basılı tablo | R1 | DY5 |
| DB08 | Tekil M içeren 3 × 3 problem | 1/3, 1/2, 1, ±i, ∞ | elle | R1 | DY5 |
| DB09 | NAFEMS FV32, daralan konsol levha | altı frekans: 44,623 · 130,03 · 162,70 · 246,05 · 379,90 · 391,44 Hz | NAFEMS; Abaqus'ün basılmış sonuçları | R1, R3 | DY8 |
| DB10 | Serbest-serbest kiriş, elastik mesnetli kiriş, uç kütleli kiriş | frekanslar | frekans denklemi | R1 | DY8 |
| DB11 | İki serbestlikli bağlaşık sarkaç, m₂ = 1…3 | sapma indisi | du Bois ve ark. 2009 | R1 | DY9 |
| DB12 | Yerel sönümleyicili zincir | karmaşık modlar, FRF | yoğun çözüm | R2 | DY5, DY11 |
| DB13 | Viskoelastik (genelleştirilmiş Maxwell) kiriş | sönümlü özdeğer | iç değişkenli doğrusal sistem ile doğrusal olmayan özdeğer | R2 | DY10 |
| DB14 | ζ = 10⁻⁴ ile keskin tepe | banttaki en büyük FRF | kapalı biçim | R1 | DY12 |
| DB15 | Beyaz gürültü altında çok serbestlikli sistem | kovaryans | Lyapunov denklemi | R2 | DY16 |
| DB17 | 2009'un kanıtlı örneği: ε = 1 ve 5, kare hücre, skaler dalga | üçüncü ve dördüncü bandın arası | Hoang, Plum, Wieners: hesaplanan (17,26; 19,19), kanıtlanan (18,2; 18,25) | R1 | RB1, E2 |
| DB18 | Bir ucu tutulu çubuk, kayıp faktörü 0,02 ve 0,002, üç rezonans | banttaki en büyük yer değiştirme, hız, ivme | tan(kL)/(Ek), 1/cos(kL) | R1 | RB4, RB5 |
| DB16 | Serbest alüminyum plaka (ED1) | ölçülmüş frekanslar | deney | R6 | DY8, **NOT VERIFIED** |
