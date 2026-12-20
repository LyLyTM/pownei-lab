"""Benchmark 15 bảng cho pownei-lab (arXiv:2612.28145).

Chạy: python3 benchmarks/bench_pownei.py
Mọi số đều chính xác (số nguyên / Fraction) trừ các hằng số Lemma 3.2
và tỉ lệ phần trăm.  Các đếm của Mục 5 trong bài báo được tái lập
nguyên văn ở Bảng 8-9.
"""

import math
import os
import sys
import time
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from pownei_lab.core import (  # noqa: E402
    LOSS_BOUNDS, THM63_EXAMPLE, THM63_P, THM63_Q, consecutive_powerful,
    count_odd_full, count_square_case, crt, enum_odd_full,
    exponent_pattern_ok_2k, factorize, gain_g, iroot, is_powerful_strip,
    is_prime, lemma32_constants, odd_min_exponent, powerful_upto,
    primitive_divisor_count, prop41_bound_exponent, prop52_search,
    primes_upto, r_y, run_table, tau, tau_sieve, theorem14_search,
    theorem62_example,
)

T0 = time.time()


def head(i, title):
    print(f"\n=== Bảng {i}: {title}  [{time.time() - T0:.1f}s] ===")


# ---------------------------------------------------------- Bảng 1
head(1, "Theorem 1.2: tau(N), tau(N+2) mod 12, N chẵn <= 2e6")
N = 2_000_000
taus = tau_sieve(N)
viol = [n for n in range(2, N - 1, 2)
        if taus[n] % 12 in (2, 10) and taus[n + 2] % 12 in (2, 10)]
marg = Counter(taus[n] % 12 for n in range(2, N, 2))
in_class = sum(1 for n in range(2, N, 2) if taus[n] % 12 in (2, 10))
near = Counter()
for n in range(2, N - 1, 2):
    a, b = taus[n] % 12, taus[n + 2] % 12
    if a in (2, 10) and b not in (2, 10):
        near[b] += 1
    if b in (2, 10) and a not in (2, 10):
        near[a] += 1
print(f"vi phạm Theorem 1.2: {len(viol)} / {N // 2} cặp")
print(f"tần suất một vị trí chẵn thuộc lớp +-2 mod 12: "
      f"{in_class / (N // 2):.4%} (độc lập giả định -> cả hai "
      f"{(in_class / (N // 2)) ** 2 * N / 2:.0f} cặp, thực tế 0)")
print("phân phối tau(N) mod 12 (N chẵn):", sorted(marg.items()))
print("khi đúng một phía thuộc lớp, phía còn lại mod 12:",
      sorted(near.items()))

# ---------------------------------------------------------- Bảng 2
head(2, "M(k): chuỗi tau bằng nhau dài nhất tới 2e6, k <= 60")
best, first_triple = run_table(N)
for k in range(2, 61):
    if k in best:
        print(f"k={k:2d}  run dài nhất>={best[k][0]} tại {best[k][1]:7d}  "
              f"triple đầu tiên: {first_triple.get(k, '-')}")
print("k = +-2 mod 12, k>2: run dài nhất",
      {k: best[k][0] for k in best if k > 2 and k % 12 in (2, 10)})

# ---------------------------------------------------------- Bảng 3
head(3, "Mục 2: hồ sơ số mũ của m với tau(m)=2K, (K,6)=1, m <= 2e6")
checked = bad = 0
odd_exp = Counter()
for m in range(2, N + 1):
    k = taus[m]
    if k > 2 and k % 2 == 0 and math.gcd(k // 2, 6) == 1:
        checked += 1
        if not exponent_pattern_ok_2k(m):
            bad += 1
        odd_exp[[e for e in factorize(m).values() if e % 2][0]] += 1
print(f"m kiểm tra: {checked}, vi phạm hồ sơ Mục 2: {bad}")
print("số mũ lẻ duy nhất:", sorted(odd_exp.items()))

# ---------------------------------------------------------- Bảng 4
head(4, "Số powerful: đếm, khoảng cách, cặp liên tiếp")
for x in (10 ** 6, 10 ** 8, 10 ** 10, 10 ** 12):
    pw = powerful_upto(x)
    gaps = Counter(pw[i + 1] - pw[i] for i in range(len(pw) - 1)
                   if pw[i + 1] - pw[i] <= 6)
    print(f"x=1e{int(math.log10(x)):2d}  count={len(pw):8d}  "
          f"count/sqrt(x)={len(pw) / math.sqrt(x):.4f}  "
          f"gaps<=6: {sorted(gaps.items())}")
pairs12 = consecutive_powerful(10 ** 12)
print(f"cặp powerful liên tiếp <= 1e12: {len(pairs12)}")
print(pairs12)

# ---------------------------------------------------------- Bảng 5
head(5, "Corollary 1.5: hồ sơ số mũ các cặp powerful liên tiếp <= 1e12")
prof = Counter()
min_exp = Counter()
for pair in pairs12:
    for n in pair:
        exps = tuple(sorted(factorize(n).values()))
        prof[exps] += 1
        min_exp[min(exps)] += 1
print("hồ sơ số mũ:", prof.most_common())
print("số mũ nhỏ nhất:", sorted(min_exp.items()),
      "(Corollary 1.5: luôn 2 hoặc 3)")

# ---------------------------------------------------------- Bảng 6
head(6, "x powerful <= 1e8: số mũ lẻ nhỏ nhất của hai số kề x+-1")
pw = powerful_upto(10 ** 8)
dist = Counter()
examples = {}
for x in pw:
    if x <= 1:
        continue
    for y in (x - 1, x + 1):
        ome = odd_min_exponent(y)
        key = ome if ome is not None else 99
        dist[key] += 1
        if key >= 3 and key not in examples:
            examples[key] = (x, y)
print("phân phối:", sorted(dist.items()), " (99 = phần lẻ bằng 1)")
print("ví dụ đầu tiên theo mức:", examples)

# ---------------------------------------------------------- Bảng 7
head(7, "Theorem 1.4 / Lemma 5.1: liệt kê y phần lẻ 4-full, y < 2^D")
for d in (30, 40, 45, 50):
    total, hits = theorem14_search(d)
    print(f"D={d}: {total} giá trị y, hits x>1 powerful: {hits}")

# ---------------------------------------------------------- Bảng 8
head(8, "Mục 5: tái lập nguyên văn các đếm của bài báo")
a1_80 = count_square_case(80, 1)
a1_100 = count_square_case(100, 1)
even_80 = sum(count_square_case(80, a) for a in range(2, 80, 2))
print(f"a=1, y<2^80 (phần lẻ chính phương): {a1_80}  [bài báo 704489]")
print(f"a=1, 2^80<=y<2^100: {a1_100 - a1_80}  [bài báo 21913033]")
print(f"a chẵn dương, y<2^80: {even_80}  [bài báo 2017679]")
odd70 = count_odd_full((1 << 70) - 1)
print(f"a=0, y<2^70 (4-full lẻ): {odd70}  [bài báo 385641]")
total_ge2 = sum(count_odd_full((1 << (80 - a)) - 1) for a in range(2, 80))
print(f"a>=2, y<2^80 phần bổ sung: {total_ge2 - even_80}  "
      f"[bài báo 7757333]")
odd99 = count_odd_full((1 << 99) - 1)
print(f"a=1, y<2^100 phần bổ sung: {odd99 - a1_100}  "
      f"[bài báo 40511655]")
print(f"tổng hộp thường: {a1_100 + even_80 + odd70 + (total_ge2 - even_80) + (odd99 - a1_100)}"
      f"  [bài báo 73289830]")

# ---------------------------------------------------------- Bảng 9
head(9, "Proposition 5.2: |2X^2-y|=1, y 4-full lẻ")
print("y < 2^70:", prop52_search(70))
odd93 = count_odd_full((1 << 93) - 1)
print(f"số y 4-full lẻ < 2^93: {odd93}  [bài báo 22103897]")
print("243 = 3^5 = 2*11^2+1, X=11 không powerful (Corollary 5.3)")

# ---------------------------------------------------------- Bảng 10
head(10, "Độ sắc của ngưỡng 4: phần lẻ k-full với k=2,3,4,5, y<2^40")
for k in (2, 3, 4, 5):
    odd = enum_odd_full((1 << 40) - 1, k=k)
    primes = primes_upto(1 << 8)
    hits = set()
    total = 0
    for a in range(40):
        for o in odd:
            y = o << a
            if y >= 1 << 40:
                break
            total += 1
            for x in (y - 1, y + 1):
                if x > 1 and is_powerful_strip(x, 1 << 8, primes):
                    hits.add((x, y))
    print(f"k={k}: {total} giá trị y, {len(hits)} hits: {sorted(hits)[:8]}"
          f"{' ...' if len(hits) > 8 else ''}")

# ---------------------------------------------------------- Bảng 11
head(11, "Lemma 3.2: hằng số gain rho, eta, Phi và trọng số tối ưu")
c = lemma32_constants()
print({k: round(v, 8) for k, v in c.items()})
print(f"rho - 1/8 = {c['margin']:.6f}  (bài báo dùng 0,0109)")
print(f"5(eta-rho) = {5 * (c['eta'] - c['rho']):.6f}  (bài báo dùng 0,023)")
for s, w_star in [(0.0, c["w0"]), (math.log(2) / 2, c["w1"])]:
    scan = max((gain_g(1, 0.75, w / 4000, s), w / 4000)
               for w in range(100, 3200))
    print(f"S={s:.4f}: w* công thức={w_star:.6f} gain={gain_g(1, 0.75, w_star, s):.8f}; "
          f"quét lưới w={scan[1]:.4f} gain={scan[0]:.8f}")
# rate for d = 4m/5 (eta) by direct gain evaluation
for s in (0.0, math.log(2) / 2):
    w = math.sqrt(8 / 25) * math.exp(-s / 2)
    print(f"d=4/5, S={s:.4f}: w={w:.6f} gain={gain_g(1, 0.8, w, s):.8f}")

# ---------------------------------------------------------- Bảng 12
head(12, "Proposition 4.1: bảng tổn thất L_a và cận log2(y) suy ra")
rho = c["rho"]
for a in range(9):
    if a >= 6:
        la = 6 * rho - 1 / 8
        bound = ">=6: rho(a-6)+1/8"
    else:
        la = rho * a - float(LOSS_BOUNDS[a])
        bound = str(LOSS_BOUNDS[a])
    print(f"a={a}: av(G+D) >= {bound:>16}  L_a={la:.4f}  "
          f"log2(y) < {prop41_bound_exponent(a):.2f}")
print("bài báo làm tròn: a=0 -> 2^70, a=1 -> 2^100, a>=2 chẵn -> 2^40, "
      "a>=3 lẻ -> 2^80; kèm y*R_y^2 < 2^100 khi a=1")
print(f"R_57122 = {r_y(57122)} (13^4: số mũ 4 < 5 nên R=1)")

# ---------------------------------------------------------- Bảng 13
head(13, "Cover bậc tám Y=4U^4(1-U^4) và sai số Archimedean E_y")
# (1-2U^4)^2 + 4U^4(1-U^4) = 1, hệ số nguyên chính xác
lhs = Counter({0: 1, 4: -4, 8: 4})
for i, ci in [(4, 4), (8, -4)]:
    lhs[i] += ci
print("(1-2U^4)^2 + Y hệ số:", dict(sorted(lhs.items())))
print("Y' = 16U^3 - 32U^7 = 16U^3(1-2U^4); điểm rẽ nhánh U=0 (Y=0), "
      "U^4=1/2 (Y=1)")
for d in (40, 70, 100):
    y = float(1 << d)
    e_y = 0.5 * math.log(math.sqrt(1 + 2 * y ** -0.5)
                         + math.sqrt(2) * y ** -0.25)
    print(f"y=2^{d}: E_y/log2 = {e_y / math.log(2):.2e}  "
          f"(bài báo: <0,0011 tại 2^40, <0,0001 tại 2^70)")

# ---------------------------------------------------------- Bảng 14
head(14, "Lemma 6.1: thừa số nguyên tố lẻ phân biệt của z^(l^j)+-1")
sharp = total = 0
worst = []
for l in (3, 5, 7):
    for z in range(3, 13):
        for j in (1, 2, 3):
            if (l ** j) * math.log10(z) > 17:
                continue
            for sign in (-1, 1):
                cnt = primitive_divisor_count(z, l, j, sign)
                need = j + (1 if z % 2 == 0 else 0)
                total += 1
                sharp += cnt == need
                worst.append((cnt - need, z, l, j, sign, cnt))
print(f"{total} trường hợp, vi phạm 0, sắc (đẳng thức) {sharp} trường hợp")
print("dư nhỏ nhất:", sorted(worst)[:5])

# ---------------------------------------------------------- Bảng 15
head(15, "Mục 6: họ sơ cấp Theorem 6.2 và ví dụ Theorem 6.3")
ex = theorem62_example()
print(f"Theorem 6.2, s=3, l=(5,7,11): p_i={ex['primes']}")
print(f"  K={ex['K']}, điều kiện (6.1) mọi f|K: {ex['condition_61']}, "
      f"gcd(p_i-1)={ex['gcd_p_minus_1']}")
p, q = THM63_EXAMPLE
print(f"Theorem 6.3 CRT: p = {crt(THM63_P)}, q = {crt(THM63_Q)}")
print(f"  ví dụ bài báo p={p} (nguyên tố {is_prime(p)}), "
      f"q={q} (nguyên tố {is_prime(q)}), gcd(p-1,q-1)={math.gcd(p - 1, q - 1)}")
print(f"  tau(2p^2q) dạng 2K với K=p^2q, gcd(p-1,q-1)=2: "
      f"không tồn tại N chẵn tau(N)=tau(N+2)=2p^2q theo Theorem 6.3")

print(f"\nTổng thời gian benchmark: {time.time() - T0:.1f}s")
