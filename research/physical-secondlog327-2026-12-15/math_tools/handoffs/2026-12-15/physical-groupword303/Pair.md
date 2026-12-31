# 两行极弱钉的交叉极限与基本表示的极值

沿 [G3–G7](Group.md) 的精细背景。仅有一个二分段，两行逐步取反号，允许整体换号随步变化。令
\[
 a=\alpha(6\beta),\quad f=1-4a,\quad q=1-12a^2,\qquad
 w=4a^2+f^2=1-8a+20a^2,\quad
 r=q^m,\quad s=w^m,\quad \kappa=32/27.
\]
令 \(X\) 为单位四元数的 Haar 实部，密度 \(2\sqrt{1-x^2}/\pi\)。
对 \(m\ge\lceil a^{-2}\rceil\) 有
\[
\begin{split}
 \sup_{\mathcal F}\mathrm{TV}(\nu_{\mathcal F},H^2)
   &=\frac8{3\pi}\,E\sqrt{(r-s)^2+8s(r+s)X^2}+O(r^\kappa),\\
 \sup_{\mathcal F}\left\|\frac{d\nu_{\mathcal F}}{dH^2}-1\right\|_\infty
   &=4(r+3s)+O(r^\kappa).
\end{split}                                                     \tag{1}
\]
两式常数对所有 \(\beta\ge0\) 一致，下端均取全单位背景。\(r\to0\) 自动保证段长门槛，因为 \(-\log q\le48a^2\)。

若 \(\beta\to0,\ m\to\infty,\ m\beta^2\to\tau\in[0,\infty]\)，则 \(s/r\to z=e^{-12\tau}\)，无穷取零。把 (1) 除以 \(r\) 后的极限即把 \((r,s)\) 换成 \((1,z)\)。在 \(\tau=0\) 时 TV 与密度的常数为 \(128/(9\pi^2),16\)，在 \(\tau=\infty\) 时为 \(8/(3\pi),4\)。由 Bessel 幂级数 \(f=I_3(6\beta)/I_1(6\beta)=3\beta^2/2+O(\beta^4)\)，故 \(\log(w/q)=-8f+O(f^2)=-12\beta^2+O(\beta^4)\)。若 \(\inf\beta>0\) 且 \(r\to0\)，由 \(q-w=8af\) 和 \(ma^2\to\infty\) 亦有 \(s/r\to0\)。

## 任意方向下的精确凸比较

用 \(R(U,V)x=UxV^{-1}\) 表示 \((1,1)\) 块的实形式。对 \(H^2\) 它是 \(SO(4)\) 的 Haar，因左右乘的像含所有把 1 送到任意单位四元数的左乘，且同时共轭给出 1 的整个稳定子 \(SO(3)\)。实形式的复化就是两基本表示的张量积，第二支对偶与本身等价。

单步暂略共同 \(X_2\)。令两钉方向为 \(u,v\)，二次乘子为 \(d=1-4\alpha(t_A),\ e=1-4\alpha(t_B)\)，均在 \([0,f]\)。写 \(P_u=uu^T\)。由 [S3](../physical-order293/Single.md)，算只含各键二次齐次项的式子时，\(A\) 可按权 \(d,1-d\) 分别替为 \(u\)、Haar，\(B\) 同理。四项给出
\[
 K=E R(AB,BA)
   =\tfrac14(1-d)(1-e)I+d(1-e)P_u+(1-d)eP_{v^{-1}}
       +deR(uv,vu).                                           \tag{2}
\]
例如固定 \(A=u\) 时对 Haar \(B\) 平均，得 \(u\Re(xu^{-1})=P_u x\)。两个都为 Haar 时再平均 \(P_u\) 得 \(I/4\)。共同 \(X_2\) 仅右乘一只正交旋转，换号可直接交换 \(A,B\)。

记
\[
 Q=1-\tfrac34(1-d)(1-e),\qquad W=\tfrac14(1-d)(1-e)+de.
\]
在 (2) 中旋转项权和 \(W\)，秩一项权和 \(Q-W\)。逐步展开矩阵积 \(M\)，全选旋转的权和为 \(S=\prod W_b\)，其余项的权和为 \(R_0-S\)，\(R_0=\prod Q_b\)。其余每项秩至多一且算子范至多一。因 \(Q\ge W\)，\(Q\le q\)，\(Q+3W=1+3de\le q+3w\)，逐个用 \((q,w)\) 替换可得
\[
 R_0+cS\le r+cs\qquad(0\le c\le3).
\]
确实替换一项时，除去该项的两乘积前者至少为后者，而 \(Q+hW\le q+hw\) 对 \(0\le h\le3\) 成立。

令 \(D=\operatorname{diag}(r,s,s,s)\)。则
\[
          M\in\operatorname{conv}\{U D V^T: U,V\in SO(4)\}.       \tag{3}
\]
证明时取任意非零实测试矩阵 \(T\)，写 \(b=\|T\|_{op}\)，\(h=\max_{O\in SO(4)}\langle T,O\rangle_{HS}\)。有 \(b\le h\le4b\)，而且右侧凸集的支持函数恰为 \(rb+s(h-b)\)。取左右均正向的奇异分解，最小奇异值可带符号。两个方向最大化可同时达到，首轴配最大奇异值，其余轴按该分解对齐。若最小项带负号，旋转最大值为奇异值之和减两倍最小奇异值。这一点可把负号吸收到一个行列式为负的正交矩阵 \(J\) 中，利用 \(\operatorname{tr}J\le2\)，于是 \(\sum\sigma_i(1-J_{ii})\ge2\sigma_4\)。故
\[
 \langle T,M\rangle_{HS}\le R_0 b+S(h-b)\le rb+s(h-b).
\]
有限维凸分离即给出 (3)。全单位背景每步为 \(\operatorname{diag}(q,w,w,w)\)，达到 \(M=D\)。

由 (3) 和 Haar 左右不变，任意凸函数 \(\psi\) 满足
\[
 E_{H^2}\psi\big(4\langle M,R(U,V)\rangle_{HS}\big)
 \le E_{H^2}\psi\big(4\langle D,R(U,V)\rangle_{HS}\big).
\]
这是单独基本块的有限段精确极值。取 \(\psi=|\cdot|\) 控制 TV，密度峰值由 \(4(r+3s)\) 控制并在 \(R=I\) 达到。写 \(U=(u_0,\ldots,u_3),V=(v_0,\ldots,v_3)\)，
\[
 \langle D,R(U,V)\rangle_{HS}
 =(r+3s)u_0v_0+(r-s)\sum_{i=1}^3 u_iv_i.
\]
先对 \(V\) 积绝对值并用 \(E|X|=4/(3\pi)\)，再乘反演系数 4 与 TV 的 \(1/2\)，即得 (1) 主项。

## 所有其余块的统一余项

对 \((n,m)\notin\{(0,0),(1,1)\}\)，单步可在 G3 的频率界之外再取
\[
   \|K_{n,m}\|\le1-128a^2/9\le q^{32/27}.                        \tag{4}
\]
同标号 \(n=m\ge2\) 由 G5 的 \(1-16a^2(1-1/(n+1)^2)\) 得到。差至少二由 \(1-4a\) 得到。余下两种需加强极弱钉时的估计。

逐项用 Cauchy 于 \(J_j=j!(2/t)^j I_j(t)=\sum_{k\ge0}(t^2/4)^k/(k!(j+1)_k)\)，因 \((j+1)_k^{-1}\) 对 \(j\) 对数凸，得 \(J_2^2\le J_1J_3\)，故 \(f_1(t)^2\le 3f_2(t)/2\)。零钉取极限。若一支平凡，G3 的 \(1-3a\) 可与 \(3(1-4a)/2\) 取小。按 \(a\le1/6\)、\(a\ge1/6\) 分别用前者、后者，均满足 (4)。

若两支非平凡且差一，\(a\le1/6\) 用 G5 的 \(1-3a/2-20a^2/3\)。\(a\ge1/6\) 时用 \(f_1\le1/4+f_1^2\le7/4-6a\)，G4–5 给
\[
 \|K_{n,m}\|\le(7/4-6a)(1-8a/3)+(1-4a)8a/3
         =7/4-8a+16a^2/3.
\]
减去 (4) 右侧第一个界后为凸二次式，在 \(1/6,1/4\) 均小于零。故 (4) 成立。G7 留 \(\lceil a^{-2}\rceil\) 步作频率求和，其余步用 (4)，此处 \(q^\kappa\) 虽小于 G7 表述的 \(q\)，但 \(-\log q^\kappa\le48\kappa a^2\) 仍使预留代价一致有界。反演后所有这些块合计 \(O(r^\kappa)\) 于一致范数。(1) 得证。

## 复算

在本目录运行 \(\texttt{python3 -IB pair.py}\)。有限复算覆盖四元数矩阵的全元素、两种换号与若干共同因子、支持函数不等式所需的标量比较、分段的余项多项式以及端点常数。解析论证负责连续方向、任意长度和任意标号。
