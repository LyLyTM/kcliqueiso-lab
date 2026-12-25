# kcliqueiso-lab

**Số cô lập k-clique toàn phần `iota_t(G, k)`** — phòng thí nghiệm
**exact**, thư viện chuẩn Python thuần.

> English summary: exact laboratory on the total `k`-clique isolation
> number (Xiao–Zhang, arXiv:2612.41321, abstract only). `D` is total
> `k`-clique isolating if `G[D]` has no isolated vertices and
> `G - N[D]` is `K_k`-free; the abstract reports `iota_t(G,k) <=
> 2n/(k+2)` for `k >= 3`, connected `n >= k+2` (Cao–An–Wu), with a
> complete equality characterisation in the paper. This lab censuses
> all labelled connected graphs up to `n = 6` (26,704 graphs; `n = 7`
> spot census: 1,866,256 graphs, `iota_t` only 0 or 2 for `k = 3, 4`)
> and computes `iota_t` exactly by bitmask enumeration. Findings:
> `iota_t` is never 1, and `iota_t = 0` iff `G` is `K_k`-free, so at
> the minimal order `n = k+2` equality holds exactly for graphs
> containing a `K_k` (521 of 728 at `k = 3`; 4,746 of 26,704 at
> `k = 4`), while below the hypothesis (`n = k+1`) every graph
> containing a `K_k` violates the bound — `n >= k+2` is load-bearing.
> An extremal family attaining equality at every scale: blocks of
> `K_{k+1}` plus a pendant leaf, joined leaf-to-leaf in a path or ring
> (`iota_t = 2` per block of `k+2` vertices, verified `k = 3, 4, 5`,
> up to 4 blocks and 5-block ring); joining blocks clique-to-clique
> instead collapses `iota_t` to about half the bound. Dropping
> totality collapses the census values from 2 to 1 almost everywhere.
> For `k = 2` the `n = 6` equality graphs are exactly the 60 labelled
> `C6`, and `C7` gives `iota_t = 4 > 7/2`, the known exception. A
> greedy adjacent-pair heuristic is exact on almost all random graphs
> tested but fails on the extremal chain (8 vs 6).

## Nguồn cảm hứng và phạm vi

Bài báo: *On graphs with maximum total k-clique isolation number*
(Wei Xiao, Gang Zhang, arXiv:2612.41321, nộp 24/12/2026). Lab này
**chỉ đọc abstract**, không đọc toàn văn. Abstract định nghĩa tập cô
lập k-clique toàn phần và `iota_t(G, k)`, ghi `iota_t(G, 1)` là số
thống trị toàn phần, cận `iota_t(G, 2) <= n/2` cho đồ thị liên thông
khác `C7`, `n >= 4` (Boyer–Goddard–Henning, đặc trưng đẳng thức bởi
Chen–Chen–Cui), và cận `iota_t(G, k) <= 2n/(k+2)` cho `k >= 3`, liên
thông, `n >= k+2` (Cao–An–Wu); bài báo đặc trưng đầy đủ đồ thị đạt
đẳng thức (khẳng định của tác giả; lab không tái lập chứng minh hay
danh sách cực trị gốc — cần toàn văn).

## Phát hiện chính

1. **Census đầy đủ n <= 6, k = 1..4** (đồ thị có nhãn liên thông):
   mọi ca trong giả thiết (`k >= 3, n >= k+2`; `k = 2, n >= 4` trừ C7
   ở n = 7) đều thỏa cận, 0 vi phạm. Phân phối chỉ nhận giá trị
   0 hoặc 2 khi `k >= 3` ở các cỡ này.
2. **`iota_t` không bao giờ bằng 1; bằng 0 iff không chứa K_k.**
   Hệ quả: tại `n = k+2` cận bằng 2 và đẳng thức đúng chính xác các
   đồ thị chứa K_k (k = 3: 521/728; k = 4: 4.746/26.704). Dưới giả
   thiết `n = k+1`, mọi đồ thị chứa K_k đều vi phạm (k = 3: 19/38;
   k = 4: 61/728) — điều kiện `n >= k+2` chịu lực.
3. **Họ cực trị mọi thang đo**: khối `K_{k+1}` + một lá treo ở một
   đỉnh clique (k+2 đỉnh/khối), nối các khối **lá–lá** thành đường
   hoặc vòng. Lập luận đếm: để giết mọi K_k trong một khối, D phải
   chạm phần trong clique của khối đó (lá và các khối khác chỉ kề
   đỉnh gắn của khối này, mà `K_{k+1}` trừ đỉnh gắn vẫn chứa K_k);
   một đỉnh D trong clique cần một đỉnh D kề nó, đỉnh kề đó hoặc
   trong cùng khối, hoặc là lá của khối — trong cả hai trường hợp
   cặp này không giúp khối khác, nên mỗi khối tốn đúng 2 đỉnh D và
   `iota_t = 2·số khối = 2n/(k+2)`. Kiểm máy k = 3, 4, 5, 1–4 khối
   và vòng 5 khối (k = 3).
4. **Chỗ nối khối chịu lực**: nối clique–clique hoặc đỉnh gắn–đỉnh
   gắn thì `iota_t` sụp còn 2/3/4 tại 2/3/4 khối (k = 3, cận
   4/6/8); nối lá–đỉnh gắn cho 3/5/6. Cực trị nằm ở việc các khối
   chỉ chạm nhau qua đỉnh không giết được clique của nhau.
5. **Ablation tính toàn phần**: bỏ điều kiện `G[D]` không đỉnh cô
   lập thì census n = 6, k = 3 sụp từ {0: 3.571, 2: 23.133} xuống
   {0: 3.571, 1: 23.133} — ở mọi đồ thị n = 6 chứa tam giác đều có
   một đỉnh mà lân cận đóng của nó chạm mọi tam giác; tính "total"
   là thứ ép giá trị lên 2. Với k = 2:
   {2: 26.644, 3: 60} xuống {1: 24.514, 2: 2.190}.
6. **k = 2 và k = 1**: n = 6, k = 2 đẳng thức đúng 60 đồ thị, tất cả
   6 cạnh — đúng số C6 có nhãn (5!/2 = 60). C7 cho `iota_t = 4 >
   7/2` (ngoại lệ đã biết trong abstract). k = 1 (thống trị toàn
   phần) vượt n/2 ở 420/26.704 đồ thị n = 6, cực đại 4.
7. **Heuristic tham lam cặp kề**: đúng trên 180/180 đồ thị liên
   thông G(15, 0,3) và 73/74 G(20, 0,15) lấy mẫu, nhưng hỏng trên
   chính họ cực trị (chuỗi 3 khối k = 3: tham lam 8, tối ưu 6) vì
   nó chọn cặp lá–lá giết được nhiều tam giác bề mặt mà không đóng
   được khối nào.
8. **Đồ thị ngẫu nhiên xa cận**: G(15, 0,3) k = 3 có `iota_t = 2` ở
   274/275 đồ thị liên thông lấy mẫu (cận 6); cực trị là cấu trúc
   khối thưa, không phải đồ thị điển hình. Số tập D tối ưu tại
   n = 6, k = 3 trải 5–15 cho đồ thị chứa tam giác.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 benchmarks/bench.py   # 10 bảng, ~30 giây
```

## Giới hạn

Chỉ đọc abstract; danh sách cực trị đầy đủ của tác giả cần toàn văn —
họ khối lá–lá ở trên là họ cực trị lab tự tìm và chứng minh đếm
được, không khẳng định trùng danh sách gốc. Census đầy đủ tới n = 6
(n = 7 kiểm riêng ngoài benchmark: 1.866.256 đồ thị liên thông,
k = 3 phân phối {0: 93.243, 2: 1.773.013}, k = 4 {0: 1.291.765,
2: 574.491}, 0 vi phạm). Việc tiếp theo: đọc toàn văn đối chiếu đặc
trưng đẳng thức, census phá đối xứng n = 8–10 săn cực trị ngoài họ
khối, cận dưới packing K_k, heuristic sửa tham lam trên họ khối.
