# pownei-lab — Số powerful kề nhau và vật cản số ước của các số liên tiếp

Mô phỏng chính xác bài báo **Qi-Yang Zheng, "Powerful neighbours and a
divisor-count obstruction for consecutive integers"**
(arXiv:2612.28145, nộp 17/12/2026; đã đọc abstract + toàn văn HTML
Mục 1–6, Theorem 1.2/1.4, Corollary 1.3/1.5, Lemma 3.2/5.1/6.1,
Proposition 4.1/5.2, Theorem 6.2/6.3).

Hai kết quả chính của bài báo: (i) với mọi `N` chẵn dương, ít nhất một
trong `τ(N)`, `τ(N+2)` nằm ngoài hai lớp `±2 mod 12`; (ii) phân loại
cặp kề `(x, y)`, `x > 1` powerful (mọi số mũ nguyên tố `≥ 2`) và mọi
thừa số nguyên tố lẻ của `y` xuất hiện ít nhất 4 lần: chỉ có `(9, 8)`
và `(239², 2·13⁴)`. Cả hai dựa vào một bất đẳng thức chiều cao phổ
(Input 3.1) mà bài báo ghi rõ chưa được kiểm chứng độc lập tại đó;
phần liệt kê hữu hạn Mục 5 và Mục 6 sơ cấp thì không phụ thuộc input
này. Repo này tái lập chính xác những phần kiểm chứng được bằng số
nguyên, và ghi rõ ranh giới đó:

- **Sàng τ** tới `2·10⁶`, chuỗi `τ` bằng nhau dài nhất `M(k)`, hồ sơ
  số mũ Mục 2 cho `τ(m) = 2K`, `(K, 6) = 1`.
- **Số powerful** dạng duy nhất `a²b³` (`b` squarefree) tới `10¹²`,
  cặp powerful liên tiếp và hồ sơ số mũ của chúng.
- **Liệt kê Mục 5**: mọi `y` phần lẻ 4-full với `y < 2^D`
  (`D ≤ 50`), kiểm tra hai số kề powerful bằng đúng phép thử "bóc thừa
  số nguyên tố nhỏ + phần dư chính phương/lập phương" của bài báo;
  đếm 4-full tăng tốc bằng đếm số nguyên tố ở đuôi (prime-counting
  tail) tái lập **nguyên văn mọi đếm của Mục 5** ở cỡ đầy đủ
  `2⁸⁰/2⁹³/2¹⁰⁰`.
- **Hằng số Lemma 3.2** (`ρ`, `η`, `Φ`, trọng số tối ưu), bảng tổn
  thất `L_a` và cận Proposition 4.1, cover bậc tám `Y = 4U⁴(1−U⁴)`.
- **Mục 6 sơ cấp**: Lemma 6.1 (thừa số nguyên tố nguyên thủy), dựng
  ví dụ Theorem 6.2 bằng CRT + tìm số nguyên tố trong cấp số cộng,
  kiểm chứng CRT và ví dụ Theorem 6.3.

Thư viện chuẩn thuần, 28 test (~1,4 giây), benchmark 15 bảng
(~65 giây).

## Phát hiện chính (benchmark 15 bảng)

- **Mọi đếm hữu hạn của bài báo tái lập nguyên văn.** Đếm phân rã
  `y = 2^a·h⁴b⁶` cho đúng 704489 (`a=1, y<2⁸⁰`), 21913033
  (`2⁸⁰≤y<2¹⁰⁰`), 2017679 (`a` chẵn, `y<2⁸⁰`); đếm 4-full lẻ cho
  đúng 385641 (`y<2⁷⁰`), phần bổ sung 7757333 (`a≥2`) và 40511655
  (`a=1, y<2¹⁰⁰`), tổng hộp thường 73289830, và 22103897 số 4-full
  lẻ `< 2⁹³` của Proposition 5.2. Đếm tăng tốc bằng đuôi đếm số
  nguyên tố biến liệt kê 63 triệu giá trị thành đệ quy ~22 giây.
- **Theorem 1.2 sắc theo nghĩa xác suất.** Tới `2·10⁶`: 0 vi phạm
  trong `10⁶` cặp, trong khi một vị trí chẵn thuộc lớp `±2 mod 12`
  với tần suất 1,598% — độc lập giả định sẽ cho ~255 cặp cả hai phía
  thuộc lớp. Khi đúng một phía thuộc lớp, phía còn lại gần như chỉ
  là `0/4/8 mod 12` (6087/12985/12868 lần, còn lại 19 lần).
- **Triple `τ = k` cho `k ≡ ±2 (mod 12)` cực hiếm ở quy mô nhỏ.**
  Tới `2·10⁶` chưa có triple nào cho `k = 10, 14, 22, 26, 34, 38`
  (run dài nhất 2, 2, 1, 1, 1, 1), trong khi `k = 8` có run 7 và
  `k = 12, 16` có run 5. Cận trên `M(2K) ≤ 3` của Corollary 1.3
  không phải chỗ khó ở quy mô này — cận dưới (tồn tại triple) mới là
  phần chưa chạm tới, đúng như bài báo ghi "no claim to the lower
  bound".
- **Hồ sơ số mũ Mục 2 khớp tuyệt đối**: 19819 số `m ≤ 2·10⁶` với
  `τ(m) = 2K`, `(K,6)=1`, `K>1`: 0 vi phạm; số mũ lẻ duy nhất là 1
  trong 19807 trường hợp, 9 trong 9 trường hợp, 13 trong 3 trường
  hợp — nhánh "số mũ lẻ ≥ 9" gần như không bao giờ xuất hiện tự
  nhiên.
- **Ngưỡng exponent 4 là sắc.** Với `y < 2⁴⁰`, số hit `x > 1`
  powerful kề `y` phần lẻ `k`-full: `k=2`: 47 hit, `k=3`: đúng 3 hit
  `(9,8)`, `(12168, 12167=23³)`, `(57121, 57122)`, `k=4`: đúng 2 hit
  của Theorem 1.4, `k=5`: chỉ `(9,8)`. Nới ngưỡng xuống 3 chỉ thêm
  đúng một cặp tới tận `2⁵⁰` (643318 giá trị `y`).
- **Số kề của số powerful gần như luôn có thừa số lẻ mũ 1.** Với
  `x` powerful `≤ 10⁸`, hai số kề `x±1`: số mũ lẻ nhỏ nhất bằng 1
  trong 42058/42086 trường hợp; các ngoại lệ duy nhất là 25 trường
  hợp kề powerful, `(12168, 12167)` mũ 3, `(57121, 57122)` mũ 4 và
  `(9, 8)` phần lẻ bằng 1.
- **Cặp powerful liên tiếp**: 18 cặp tới `10¹²`, số mũ nhỏ nhất luôn
  2 (34/36 thành viên) hoặc 3 (2/36), khớp Corollary 1.5; hồ sơ phổ
  biến nhất `(2,)`, `(2,2)`, `(2,2,3)`, `(2,2,2)` mỗi loại 4 lần.
  Đếm powerful/`√x` tăng chậm 2,027 → 2,158 từ `10⁶` tới `10¹²`.
- **Hằng số gain khớp công thức và tối ưu thật**: `ρ = 0,135910`,
  `η = 0,140513`, `Φ = −0,426062`; biên `ρ − 1/8 = 0,010910` (bài
  báo dùng 0,0109) và `5(η−ρ) = 0,023017` (bài báo dùng 0,023).
  Quét lưới trọng số `w` xác nhận `w* = √5/4·e^{−S/2}` là tối ưu của
  `G(1, 3/4, w, S)` tại cả hai chiều cao `S = 0` và `S = (log 2)/2`.
  Cận suy ra `log₂y < 69,69 / 99,34 / 39,32 / 66,96` cho
  `a = 0 / 1 / 4 / 3` trước khi bài báo làm tròn thành
  `2⁷⁰ / 2¹⁰⁰ / 2⁴⁰ / 2⁸⁰`.
- **Mục 6 dựng được tường minh**: ví dụ Theorem 6.2 với `s=3`,
  `l=(5,7,11)` cho `p_i = 5430003503, 3041667751, 202455751`,
  `gcd(p_i−1) = 2`, điều kiện (6.1) đúng mọi `f | K`; CRT của
  Theorem 6.3 rút gọn đúng `p ≡ 444121429753 (mod 6754420827000)`,
  `q ≡ 292008251 (mod 984753000)` và ví dụ của bài báo thỏa mọi đồng
  dư kèm `gcd(p−1, q−1) = 2`. Lemma 6.1: 88 trường hợp, 0 vi phạm,
  đẳng thức 30 trường hợp.

## Giới hạn

- Không kiểm chứng Input 3.1 (bất đẳng thức chiều cao phổ) — đúng
  như bài báo tự ghi, Theorem 1.2/1.4 nên đọc như hệ quả của input
  đó. Phần tái lập ở đây là liệt kê hữu hạn Mục 5 (ở cỡ đếm đầy đủ,
  cỡ tìm kiếm `y < 2⁵⁰` thay vì `2¹⁰⁰`), hằng số Mục 3–4 và Mục 6.
- Tìm kiếm Theorem 1.4 tại `D ≤ 50` dùng cùng phép thử bóc thừa số
  của bài báo nhưng chưa chạy hết hộp `2¹⁰⁰` (73 triệu giá trị `y`);
  các đếm của hộp đó thì đã tái lập nguyên văn.
- `M(k)` chỉ là cận dưới theo sàng tới `2·10⁶`.

## Chạy

```bash
python3 -m unittest discover -s tests
python3 benchmarks/bench_pownei.py
```

## English summary

Exact integer simulation of arXiv:2612.28145 (powerful neighbours and
a divisor-count obstruction). Reproduces verbatim every finite count
of the paper's Section 5 (704489 / 21913033 / 2017679 / 385641 /
7757333 / 40511655 / 73289830, and 22103897 odd 4-full integers below
2^93) using a prime-counting-tail accelerated 4-full counter; verifies
Theorem 1.2 with zero violations up to 2e6 against ~255 expected under
independence; finds no tau-triple for k = 10..38 in the ±2 mod 12
classes up to 2e6; shows the exponent-4 threshold of Theorem 1.4 is
sharp (relaxing to 3 adds exactly one pair, (12168, 12167), up to
2^50); checks the Lemma 3.2 gain constants and optimal weights, the
Proposition 4.1 loss table, and constructs/verifies the elementary
Section 6 families. The spectral height input is explicitly not
verified, mirroring the paper's own caveat. Pure standard library,
28 tests, 15-table benchmark (~65 s).
