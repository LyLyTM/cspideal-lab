# cspideal-lab

Mô hình exact quy mô nhỏ (thư viện chuẩn thuần, khử Bareiss nguyên và
`Fraction`) của **bài toán thuộc ideal dựa trên CSP**: một instance CSP
trên miền hữu hạn có tập nghiệm hữu hạn S; đa thức thuộc ideal triệt
tiêu I(S) khi và chỉ khi nó bằng 0 trên mọi điểm của S. Giới hạn bậc
≤ d biến câu hỏi thành đại số tuyến tính exact: ma trận đánh giá của
mọi đơn thức bậc ≤ d trên S, hạng của nó (hàm Hilbert H(d)) và không
gian null (các đồng nhất thức bậc bị chặn).

Cảm hứng từ abstract arXiv:2612.40016 — *A Dichotomy Theorem for
CSP-Based Ideal Membership* (Akbar Rafiey, Ashkan Soleymani, Patrick
Jaillet, nộp 23/12/2026): với mọi ngôn ngữ ràng buộc cố định trên miền
hữu tỉ hữu hạn và mọi chặn bậc, bài toán thuộc ideal hoặc đa thức
hoặc coNP-complete, kèm tiêu chuẩn đại số tường minh xác định đúng
bậc ngưỡng nơi tính khó bắt đầu (mọi số nguyên dương đều xuất hiện
làm ngưỡng, kể cả khi phép gán toàn 0 thỏa mọi instance); trường hợp
dễ tính được cơ sở đồng nhất thức bậc bị chặn và cơ sở Gröbner cắt
ngắn trong thời gian đa thức nhị phân. Lab này **chỉ đọc abstract**,
không tái lập chứng minh, tiêu chuẩn hay thuật toán gốc. Cơ chế được
hình thức hoá exact ở quy mô nhỏ: census toàn bộ quan hệ Boolean
arity 2 và 3, họ ngưỡng bậc, instance đồ thị, bậc chứng chỉ cắt ngắn
và CSP ngẫu nhiên có seed.

## Chạy

```bash
python3 -m unittest discover -s tests   # 26 test, ~2 giây
python3 benchmarks/benchmark.py         # 10 bảng exact, ~12 giây
```

## Phát hiện chính (mô hình tự đặt, exact)

- **Arity 2 không bao giờ khó theo Schaefer**: cả 16 quan hệ Boolean
  nhị phân đều bijunctive (đóng dưới majority), nên mọi ngôn ngữ
  arity-2 đều nằm trong lớp dễ của Schaefer; 120 cặp quan hệ đều có
  ít nhất lớp bijunctive chung (5 cặp chỉ còn đúng lớp đó). Arity 3
  mới xuất hiện tính khó: 54/256 quan hệ không thuộc lớp nào trong
  bốn lớp Horn/dual-Horn/bijunctive/affine (số quan hệ theo lớp:
  122/122/166/52).
- **Bậc đồng nhất thức tối thiểu không phân biệt được dễ/khó**: quan
  hệ ternary khó có bậc tối thiểu 1 ở 8 quan hệ (kiểu exactly-1 /
  exactly-2 và biến thể có dấu, ví dụ 1-in-3 với x+y+z−1) và 2 ở 46
  quan hệ còn lại; quan hệ dễ cũng trải cả hai bậc (96 bậc 1, 105
  bậc 2). NAE-3 khó nhưng bậc tối thiểu 2. Với quan hệ nhị phân, bậc
  tối thiểu chỉ phụ thuộc |R|: 0/1/1/2/2 cho |R| = 0/1/2/3/4 (bậc 2
  ở |R|=4 là đồng nhất thức miền x²−x).
- **Ngưỡng bậc tùy ý ngay cả khi toàn 0 thỏa**: quan hệ a ≤ b trên
  {0..m}² có đồng nhất thức bậc tối thiểu đúng m+1 (đa thức
  ∏_{j=0}^m (x−y+j)), kiểm chứng m = 1..7; H(d) = C(d+2,2) cho
  d ≤ m rồi bão hoà tại |S| = (m+1)(m+2)/2. Quan hệ unary {0..m}
  cũng cho ngưỡng m+1. Đây là tương tự ở mức bậc đồng nhất thức của
  hiện tượng "mọi số nguyên dương đều là ngưỡng" trong abstract,
  không phải ngưỡng độ phức tạp gốc.
- **Bậc chứng chỉ cắt ngắn tách khỏi bậc đồng nhất thức**: chu trình
  XOR lẻ vô nghiệm nên hằng số 1 (bậc 0) thuộc ideal, nhưng chứng
  chỉ theo generator cấm-tuple cần bậc đúng 4 với mọi n = 3, 5, 7 đã
  kiểm. Đường EQ: x₁−xₙ bậc 1 nhưng chứng chỉ cấm-tuple cần bậc 3
  (generator trực tiếp xᵢ−xᵢ₊₁ chỉ cần 1) — lựa chọn generator làm
  phình bậc chứng chỉ. Đường OR: ∏(1−xᵢ) bậc n và chứng chỉ cũng
  đúng n, không có đường tắt. Đường IMP: x₁(1−xₙ) bậc 2 nhưng chứng
  chỉ tăng theo n (2,3,4,4,5,5,5 cho n = 2..8).
- **Hàm Hilbert bão hoà rất khác nhau theo cấu trúc**: H(d) tăng tới
  |S| tại bậc bão hoà; đường OR bão hoà ở ⌈n/2⌉ dù |S| là số
  Fibonacci, đường IMP bão hoà ngay bậc 1 (|S| = n+1 điểm ngưỡng độc
  lập affine), sao OR/IMP/NAND bão hoà ở n−1 với |S| = 2^{n−1}+1,
  đồ thị đầy đủ OR bão hoà bậc 1. EQ/XOR luôn |S| ≤ 2, bão hoà bậc 1.
- **Polymorphism đếm được**: EQ giữ mọi phép toán (16/16 nhị phân,
  256/256 tam phân), XOR 4/16 và 16/256, OR và NAND 6/16 và 40/256,
  IMP 6/16 và 20/256; quan hệ khó NAE chỉ 4/16 và 6/256, 1-in-3 chỉ
  2/16 và 3/256.
- **Không gian đồng nhất thức bậc ≤ 2 của đường OR có chiều đúng
  n−1** (mỗi cạnh đóng góp (1−xᵢ)(1−xᵢ₊₁)), nên H(2) =
  C(n,≤2)−(n−1); đa thức ngẫu nhiên hệ số −2..2 bậc ≤ 2 triệt tiêu
  trên nghiệm 0/400 lần ở n = 4, 6, 8 — membership là tính chất
  codimension cao, không phải mặc định.
- **CSP ngẫu nhiên**: quan hệ ternary |R|=7, n=8: m=10→30 ràng buộc
  làm nghiệm trung bình 69,74→4,34 và chiều đồng nhất thức bậc ≤2
  tăng 1,90→32,67; |R|=6, n=10, m=30: 70/80 instance vô nghiệm (khi
  đó mọi đa thức đều là đồng nhất thức, chiều = toàn bộ không gian
  đơn thức).

## Cấu trúc

- `cspideal/model.py` — đơn thức, ma trận đánh giá, hạng Bareiss,
  nullspace `Fraction`, hàm Hilbert, census Schaefer/polymorphism,
  nghiệm CSP, đa thức dạng dict, generator cấm-tuple, bậc chứng chỉ
  trong vành thương Boolean, họ ngưỡng a ≤ b.
- `tests/test_model.py` — 26 test exact.
- `benchmarks/benchmark.py` — 10 bảng số liệu.

## Giới hạn

Chỉ đọc abstract của paper gốc; tiêu chuẩn đại số, chứng minh
dichotomy và thuật toán Gröbner cắt ngắn gốc không được tái lập.
"Bậc ngưỡng" ở đây là bậc đồng nhất thức/chứng chỉ trong mô hình tự
đặt, không phải ngưỡng độ phức tạp của paper. Census giới hạn ở quan
hệ Boolean arity ≤ 3 và instance nhỏ liệt kê được toàn bộ nghiệm.

## English summary

Exact small-scale model of CSP-based ideal membership, inspired by
the abstract of arXiv:2612.40016 (abstract only; the dichotomy proof,
algebraic criterion and truncated Gröbner algorithm are not
reproduced). Bounded-degree identities are computed by exact linear
algebra (Bareiss rank, Fraction nullspace) over the evaluation matrix
of monomials on the solution set. Findings: all 16 binary Boolean
relations are bijunctive while 54/256 ternary relations fall outside
every Schaefer class; minimum identity degree does not separate
tractable from hard relations (8 hard ternary relations have degree
1); the relation a ≤ b on {0..m}² has minimum identity degree
exactly m+1 although the all-zero assignment satisfies it; truncated
certificate degree separates from identity degree (odd XOR cycle:
constant 1 needs degree-4 certificates; EQ path: degree-1 identity,
degree-3 forbidden-tuple certificate; OR path product: certificate
degree exactly n); Hilbert saturation ranges from degree 1
(implication path) to n−1 (star). Standard library only, 26 tests,
10 exact benchmark tables.
