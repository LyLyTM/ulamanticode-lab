# ulamanticode-lab

Bài toán đường kính (diametric problem) trong metric **Ulam** trên nhóm
hoán vị — phòng thí nghiệm số nguyên **exact**, thư viện chuẩn Python thuần.

> English summary: exact-arithmetic laboratory on the Ulam diametric
> problem (Sun--Zhao--Ge, arXiv:2612.40620, abstract only). The Ulam
> distance is d(p,q) = n - LCS(p,q); an anticode of diameter at most d
> is conjectured (and proved in the paper for n above a threshold of the
> form 2^{d+O(d^{2/3})}) to have size at most (n)_d = n!/(n-d)!, with
> cylinders (d free symbols, the rest in fixed relative order) as the
> extremal families for d < n-2. Seeded branch-and-bound censuses confirm
> max = (n)_d exactly for d=2 up to n=10 and for (n,d) in
> {(4,1),(5,1),(5,3),(6,1)}, far below the stated threshold; extremals
> through the identity are exactly the cylinders for (5,2) and (6,2)
> (10 and 15 of them), while the degenerate case d = n-2 has 2^(n!/2)
> extremals (n=4: 2048 through the identity, only 6 cylinders), because
> diameter n-2 only forbids exact reverse pairs. Lifted Ulam balls
> (d-2r free symbols inserted into a radius-r ball) have exact size
> (n)_{d-2r} |B_r|; radius 1 gives ratio ((n-1)^2+1)/(n(n-1)) -> 1 for
> d=2, yet at n=6, d=2 two distinct maximal families meet in at most
> 12 of 26-30 points. Random s-subsets of a cylinder/lifted ball have a
> unique maximal extension once s >= 14 at n=6, d=2, but thousands of
> extensions at s=2. Ball sizes |B_r| are computed exactly by the RSK
> hook-length formula; |B_1| = (n-1)^2+1.

## Nguồn cảm hứng và phạm vi

Bài báo: *The Ulam diametric problem for permutations: structure, exact
bounds, and stability* (Yubo Sun, Xiaochen Zhao, Gennian Ge,
arXiv:2612.40620, nộp 24/12/2026). Lab này **chỉ đọc abstract**, không
đọc toàn văn. Abstract khẳng định: giả thuyết Devlin–Douhovnikoff —
anticode đường kính tối đa `d` trong metric Ulam trên `S_n` có cỡ tối đa
`(n)_d = n!/(n-d)!`, cực trị là cylinder với `d` ký tự tự do khi
`d < n-2` — được chứng minh khi `n` vượt ngưỡng dạng `2^{d+O(d^{2/3})}`;
tổng quát hơn, anticode cỡ vượt `Theta_d n^{d-1}` có mở rộng cực đại duy
nhất là một *lifted Ulam ball* (chèn `d-2r` ký tự tự do vào bóng Ulam
bán kính `r`); lifted ball bán kính 0 và 1 cùng cỡ `n^d + O_d(n^{d-1})`
nhưng hai lifted ball cực đại phân biệt giao nhau tối đa
`O_d(n^{d-1})` hoán vị, nên anticode gần cực đại có thể xa mọi anticode
cực đại về cấu trúc.

Lab **không** tái lập chứng minh, ngưỡng `2^{d+O(d^{2/3})}` hay hằng số
`Theta_d` của tác giả. Lab kiểm chứng exact ở `n` nhỏ: census max-clique
đồ thị đường kính `d` (branch-and-bound có seed cylinder + cận tô màu),
liệt kê anticode cực trị, cỡ/đường kính/giao của cylinder và lifted ball,
cỡ bóng bằng công thức móc RSK, đếm mở rộng cực đại bằng
Bron–Kerbosch, và các trường hợp suy biến `d = n-2`, `d = n-1`.

Định nghĩa dùng trong lab (chuẩn, khớp abstract): khoảng cách Ulam
`d(p,q) = n - LCS(p,q)`; cylinder = `d` ký tự tự do, `n-d` ký tự còn lại
giữ thứ tự tương đối cố định; lifted ball bán kính `r` = chèn `d-2r` ký
tự tự do tùy ý vào một bóng Ulam bán kính `r` của các ký tự còn lại.

## Phát hiện chính (exact, kiểm chứng bằng test/benchmark)

- **Cận `(n)_d` đúng từ `n` rất nhỏ, xa dưới ngưỡng của bài báo.**
  Census branch-and-bound (seed bằng cylinder, chỉ phải loại trừ họ lớn
  hơn) chứng minh max anticode đúng bằng `(n)_d` cho `d=2`, `n=4..10`
  (n=10: max 90, 747 nút), và `(n,d) ∈ {(4,1),(5,1),(5,3),(6,1)}`.
  Ngược lại `d=3, n=6` cận tô màu quá yếu: 20.000 nút chưa chứng minh
  xong dù cylinder cho 120 — độ khó tính toán nhảy vọt theo `d`, không
  theo `n` (d=2 tới n=10 vẫn dễ).
- **Cực trị đúng là cylinder khi `d < n-2` (ở các ca liệt kê được).**
  Anticode cực trị chứa identity: `(5,2)` có đúng 10, `(6,2)` đúng 15,
  `(6,1)` đúng 6 — tất cả đều là cylinder qua identity
  (`C(n,d)` cylinder như vậy). Không có cực trị "lạ" nào ở các ca này.
- **Suy biến `d = n-2`: cực trị nổ tung.** Đường kính `n-2` chỉ cấm các
  cặp đảo ngược chính xác (`d(p,q)=n-1` iff `q` là reverse của `p`), nên
  max `= n!/2 = (n)_{n-2}` nhưng số cực trị là `2^{n!/2}` (chọn một
  phía mỗi cặp reverse); `n=4`: 2.048 cực trị qua identity, chỉ 6 là
  cylinder trong tổng số 12 cylinder. Đây là lý do abstract phải loại
  `d >= n-2` khỏi khẳng định duy nhất cấu trúc. `d = n-1`: toàn bộ
  `S_n`, max `= n! = (n)_{n-1}`.
- **Lifted ball bán kính 1 gần cực đại nhưng giao ít.** Cỡ exact
  `(n)_{d-2r}·|B_r|`; `d=2, r=1`: tỉ lệ so `(n)_2` là
  `((n-1)^2+1)/(n(n-1))` (n=6: 13/15; n=50: 1201/1225; n=200:
  19801/19900), tiến về 1. Nhưng census `n=6, d=2` mọi họ cực đại:
  360 cylinder (cỡ 30) và 720 lifted ball r=1 (cỡ 26, mọi tâm đều cho
  họ phân biệt); giao lớn nhất cylinder–cylinder 12, cylinder–lifted 12,
  lifted–lifted 10 — họ gần cực đại chỉ chồng tối đa ~40% lên họ cực
  đại, khớp định tính hiện tượng stability của abstract. Phân bố giao
  đầy đủ ở bảng 5 của benchmark (đa số cặp giao 0).
- **Mở rộng cực đại duy nhất xuất hiện sớm.** Tại `n=6, d=2`, tập con
  ngẫu nhiên cỡ `s` của một cylinder (8 trial có seed): `s=2` có
  250–7.998 mở rộng cực đại, trung vị giảm nhanh, `s>=14` luôn duy
  nhất; lifted ball r=1 tương tự (`s>=10` duy nhất trong các trial).
  Ngưỡng thực nghiệm cỡ `Theta(n^{d-1}) = Theta(6)` ở đây là hằng số
  nhỏ, không phải tiệm cận xa.
- **Cỡ bóng exact bằng RSK.** `|B_1| = (n-1)^2+1` mọi `n` kiểm
  (2..12, và công thức móc cho tới n=200); phân bố khoảng cách từ
  identity `n=6`: `[1, 25, 181, 381, 131, 1]`, `n=8`:
  `[1, 49, 841, 6105, 17557, 14337, 1429, 1]`. Cận tầm thường
  `|A| <= |B_d|` yếu hơn `(n)_d` rất nhiều (n=10, d=2: 2.603 so 90;
  n=50, d=4: tỉ lệ ~194.244) — bài toán đường kính không tầm thường
  chính vì bóng lớn hơn cylinder nhiều bậc.
- **Greedy ngẫu nhiên gần chạm cận ở d=2, xa ở d=3.** Thứ tự ngẫu nhiên
  có seed: `n=8, d=2` greedy trung vị 56 = đúng `(8)_2` (5 trial);
  `n=7, d=3` trung vị 89 so 210; `n=8, d=3` trung vị 162, max 296 so
  336. Greedy không bao giờ vượt `(n)_d` trong mọi trial.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test
python3 -m benchmarks.bench             # 10 bảng, ~25 giây
```

Thư viện chuẩn Python thuần, không phụ thuộc ngoài. Mọi số đếm là số
nguyên/`Fraction` exact; các bảng ngẫu nhiên dùng seed cố định.

## Cấu trúc

- `ulamanticodelab/core.py` — khoảng cách Ulam (LIS/LCS), cỡ bóng RSK
  (công thức móc), cylinder/lifted ball, census max anticode
  (branch-and-bound + cận tô màu, đồ thị Cayley), liệt kê cực trị,
  mở rộng cực đại Bron–Kerbosch, giao họ bằng bitmask, greedy.
- `tests/test_ulamanticodelab.py` — 21 test exact.
- `benchmarks/bench.py` — 10 bảng số liệu.

## Hướng tiếp theo (v0.2)

Đọc toàn văn đối chiếu ngưỡng `2^{d+O(d^{2/3})}`/`Theta_d` và cấu trúc
lifted ball gốc; chứng minh max `d=3` ở `n=6,7` bằng cận mạnh hơn tô
màu (phân hoạch cylinder/ILP exact tự dựng); liệt kê cực trị `(7,2)`;
giao lifted ball theo `n` lớn bằng công thức đóng cho các căn chỉnh cực
trị; ngưỡng duy nhất mở rộng theo `s` exact cho mọi tập con của cylinder
ở `n=6`; anticode đường kính `d` trong metric Ulam trên đa tập/xâu có
ký tự lặp.

## Giấy phép

MIT — xem `LICENSE`.
