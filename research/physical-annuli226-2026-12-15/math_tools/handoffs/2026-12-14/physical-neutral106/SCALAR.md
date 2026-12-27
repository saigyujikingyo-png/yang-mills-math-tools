# 用一张无缝辅助长圆定公共标量

沿 [DETERMINANT](DETERMINANT.md) 的原格、\(H,\ell,n,\beta=\beta_m',y,V_s,e_0\) 记号，\(D\) 为该原群的李代数实维数。记
\[
 \begin{split}
 c_0&=\log j_0+\tfrac D2\log(2\pi/\beta),\\
 B_n&=n^4(3c_0+D\int f),\qquad
          F_V=\exp[r V_s B_n]\quad (V=r V_s n^4),\\
 B_{n,\beta}&=3S c_0+D\sum_{p_s}
                  \int_{-\pi}^{\pi} f(p_s,v)\frac{dv}{2\pi},
                            \qquad S=n^3V_s.
 \end{split}
\]
最后一项是 [R105 矩阵稿 (M3)](../physical-matrixwell105/README.md) 的精确每格步数，空间 \(p_s\) 取无扭角的全格。\(f\) 采用该页的同一行符号。对角度无关的普通标量，有
\[
 \begin{split}
      n B_{n,\beta}
        &= V_s B_n+D B_0+O(y^C(1+\log n)/n),\\
      \log e_0+n B_{n,\beta}&=O(\ell^{-2}).                       \tag{N77}
 \end{split}
\]
第二式在接受热矩阵极限时由 [TRANSFER (23)](../physical-segments105/TRANSFER.md) 直接得更强的 \(O(H^{-1/3})\)。下文给一条不需要矩阵极限的证明。两种取法都应保留第一式的格和误差。

第一式将 \(f\) 拆成 \(-\log\Delta+R\)。前者的时间积分精确为 \(-\omega(p_s)\)，三维 Fourier 误差用 [DETERMINANT (N60)](DETERMINANT.md) 中的五次分部积分。后者的四维 Fourier 系数由 [R105 TREE §3](../physical-momaudit105/TREE.md) 的同一奇点截断估计，模至多 \(C y^C(1+\log(2+|j|))(1+|j|)^{-5}\)。先作时间积分，空间取格和，留下 \(j=(n\mathbf a d,0)\)，\(d\in\mathbb Z^3\setminus0\)。乘 \(nS\) 后得所列误差。截断行与全行之差可先按 [R105 HEALTH](../physical-matrixwell105/HEALTH.md) 的字长矩界支付。

## 1　多取一个对数幂的辅助圆

取 \(k_*=\lceil\ell^3\rceil,\ T=n k_*\)。普通辅助积分 \(\mathcal Z_0\) 用 [BANDS (14)](../physical-segments105/BANDS.md) 和 [TRANSFER (18)](../physical-segments105/TRANSFER.md) 的 \(k_*\) 个无标记段。在这只普通圆上
\[
                |\log\mathcal Z_0-T B_{n,\beta}|\le C\ell .         \tag{N78}
\]
这一步需比 [TREE (T0)](../physical-momaudit105/TREE.md) 的 \(k\asymp\ell\) 更长，故说明增长量。仍有 \(T=\ell^{O(1)},\ T/n\ge\ell,\ \log T=O(\log\ell)\)。

* 先在 [TREE (T2)–(T4)](../physical-momaudit105/TREE.md) 用同样的树规，固定四根时间和空间圈，只去掉四条回边。所有路径换序最多 \(C(T+n)^2\) 步。高斯逆界、树坐标体积和每个槽的误差只使用 \(T,n\) 的固定次幂，仍可被 \(H^{-c}\) 支付。真带的高阶余项用该稿 [AUDIT (A1)](../physical-momaudit105/AUDIT.md) 中允许任意固定对数幂的版本。删秩比较仍只删固定维，全部对数费用 \(O(\log T+\log n+\log y)\)。图内保留模的下界 \(c/T\) 仍有效。大面余项可在 (T6) 选 \(P>2(A+3)+6\)，因为 \(V=O(\ell^{4(A+o(1))+3})\)。若直接用 \(\chi=1\) 的域，全部小面本来已有某个固定对数幂上端。
* (T5) 的时间频率误差按 \(C[\log T+y^C(1+\log n)]\) 估计。该页的非零空间波数余项只含 \(T^{-4}n^3\) 及 \(e^{-cT/n}\)，增大 \(T\) 时更小。扣掉 \(T B_{n,\beta}\)，每色的 \(T[\Phi(\phi)-\Phi(0)]\) 非正，见 [FAR (F4)](../physical-matrixwell105/FAR.md)。即便只用 [DETERMINANT §4](DETERMINANT.md) 的真空近似和 \(B_\lambda\le B_0\)，总正误差也至多 \(C k_* y^C(1+\log n)/n=o(1)\)。因此上端对数至多 \(-3c_0+O(\log T+y^C(1+\log n))=O(\ell)\)。须保留四圈的概率 Haar，未对每个时间片付一次此费用。
* 下端按 TREE §4，取四根圈均距一至多 \(\epsilon^{1/2}\ell^{-B_1}\)。其概率至少 \(H^{-D-o(1)}\)。在无扭转树矩阵的高斯上截到 \(\|X\|_2\le\epsilon\ell^{B_2}\) 并保留至少一半质量。\(B_2\) 先按维数与逆界选，\(B_1\) 取更大，使交换子背景对指数的扰动 \(O(\ell^{C-2B_1}+\ell^C\epsilon^{1/2})=o(1)\)。所有小面阈值可在选定 \(B_2\) 后放宽到覆盖整球，这是 BANDS 先选停止幂、再取标记阈值的自由度。若阈值先固定，也可用高斯面方差上端另删 \(o(1)\) 质量。无扭角的 (T4)–(T5) 给对数下端 \(-3c_0-D\ell-o(\ell)\)。

这些估计只用于无缝圆，给 (N78)。

## 2　归一

在同一个充分细的原格上
\[
       1\le K_N(k_*)\le K_N(1)\le H^C,\qquad
       K_N(k_*)=e_0^{k_*}\mathcal Z_0+O_\infty(H).
\]
第一句是首根归一和普通短迹，第二句只需 (18) 的多段回传。取对数除以 \(k_*\) 得 (N77) 第二式。另可在 (N78) 把三改为预定更大的对数幂，同时预先选 \(A\) 足够大。本文仅用三。由 (N77)，对 \(r\le L\ell\) 恰有
\[
          \log(e_0^rF_V)=-Dr B_0+O(r\ell^{-2}).
\]
没有把固定形状的普通 \(o(1)\) 直接乘上趋大的 \(r\)。
