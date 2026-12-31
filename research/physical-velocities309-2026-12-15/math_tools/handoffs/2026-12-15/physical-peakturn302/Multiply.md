# 固定正倍长的换轴能窗

沿 [峰窗独核](Audit.md) 的同一只下穿网格峰、原史、普通全尾 S1、正紧盒控制、标记上升与堆积反设，先固定 \(m\) 再取足够晚的层。下文只用实表上的一根短轴。三根短轴的数值谱相同。每次在原格转回前只固定有限批组别，整步相容加细，再扩外盒，最后升物理层。不比较异截面的有序标签。

另见 [原峰的多项式概率窗](Near.md)。该页把 峰窗独核 (3) 的一只窗改为 \(c_m\sqrt L/(\log L)^2\) 只，逐窗保留原概率和计重下端。

## 一　保留原概率代价的倍长估计

任给 \(0<r_0\le r\le r_1<\infty\)，写 \(t=rT\)，\(\mu=\mu_j(t)\)，\(V=-\mu/L\)，\(p_r(j)=e^\mu/Z(t,1)\)。常数 \(c_m,C_m,A_m\) 可依赖这只倍率紧段。\(B=\max(D,\kappa)\) 始终取自 **原 \(T\)** 的 峰窗独核。充分晚时每个
\[
              A_m\sqrt L\le R\le L/8
\]
都能在本只 \(t\) 的同一换轴谱中选至少 \(c_m R\) 个互不交的宽一窗 \(J\)，逐窗有
\[
\begin{split}
J&\subset[-C m L,-rBL-c_mR],\\
\#J&\ge X^{r(1+B)}e^{c_mR}\ge X^{4r/3}e^{c_mR},\\
p_r(J)&\ge X^{-(1-r)_+}e^{-C mR}.
\end{split} \tag{A1}
\]
常数 \(C\) 可依赖倍率紧段。取 \(R=L/m^2\)，对角选晚有 \(L^{1-o(1)}\) 个窗，逐窗计重至少 \(X^{4r/3}\exp(L^{1-o(1)})\)，概率至少 \(X^{-(1-r)_+-O(1/m)}\)。\(r<1\) 时的代价有匹配的总上端，任意固定 \(\delta>0\) 有 \(p_r\{V\ge\delta\}\le C_{m,\delta}X^{r-1}\)。另见 §三，放松概率可使计重指数超过任意预定常数。

**首指数下端。** 对 \(s\in[A_m\sqrt L,L/4]\) 置 \(x_s=1-s/L\)。[Windows (11)](Windows.md) 给 \(\log Z(T,x_s)\ge L+Bs+4b_m s^2/L\)。在本段及稍宽固定正紧段，压强单调给 \(A(x)\ge c/m\)。由 [H11](Bands.md) 的同一头尾分解，
\[
  G_r(s):=Z(rT,x_s)-X\asymp_m e^{rT A(x_s)}
  \qquad(-1\le s\le L/4+1).
  \tag{A2}
\]
确实头部至少一份，至多 \(C_m\) 份，尾误差 \(O_m((1+t)^2 e^{t A(x_s)/2})\) 在整个倍率紧段可吸收。对 \(r=1\)，因 \(B\ge1/3\)，可从上一个对数下端扣掉 \(X\)，故
\[
             T A(x_s)\ge L+Bs+4b_m s^2/L-C_m.                 \tag{A3}
\]
此处仅传递首指数下端到 \(rT\)，没有把 \(T\) 处的概率改名为新概率。

**减掉平台和一次项。** \(Ta=L+O_m(1)\)。由 (A2) 在 \(s=-1,0,1\) 的界、首指数 Lipschitz 和正中心二差，
\[
 |G_r(0)|+|G'_r(0)|+\sum_j V^2 e^\mu\le C_m X^r .
 \tag{A4}
\]
一次导用割线。二阶项用 \(v^2\le e^v+e^{-v}-2\)。取 \(\delta=r_0/8\)，令
\[
 H_r(s)=\sum_{V\ge\delta} e^{\mu+sV}.
\]
有 \(H_r(0)\le C_m X^r\)。因为 \(e^z-1-z\ge0\)，且在 \(V<\delta\) 上 \(e^{sV}-1-sV\le s^2 V^2 e^{s\delta}/2\)，
\[
\begin{aligned}
 H_r(s)&\ge G_r(s)-G_r(0)-sG'_r(0)-\tfrac12 s^2 e^{s\delta}G''_r(0)\\
       &\ge c_m e^{rT A(x_s)}
        \ge c'_m X^r\exp\{rBs+4r b_m s^2/L\} .
\end{aligned} \tag{A5}
\]
第一步用 \(e^{sV}-1-sV\le e^{sV}\) 于 \(V\ge\delta\)，其余各项的总损失由 \(rB-\delta\ge 5r_0/24\) 吸收。\(Z(t,1)\asymp_m X+X^r\)，故 (A4) 同时给出前述总概率上端。只减去 \(X\) 时 \(G_r\) 没有现成的正概率表示，(A5) 解决这一点。

**同一谱上倾斜。** 按 \(H_r(s)\) 归一成概率 \(\nu_s\)，固定幅度 \(R\) 考察 \(s\in[R,2R]\)。由 (A4)–(A5)，取 \(b=r_0 b_m\)，
\[
 \nu_s\{V\le rB+2bR/L\}\le C_m e^{-2b s^2/L}\le1/4
\]
（增大 \(A_m\)）。由 \(Z(t,1/2)\le e^{C t}+X\) 及 \(x_s\ge3/4\)，可取足够大 \(K\) 使 \(\nu_s\{V>Km\}=o(1)\)。对 \(\delta\le V\le 2Km\) 的任一宽一 \(\mu\) 窗，用 [L1](Negative.md) 和 (A5) 得
\[
                         \nu_s(J)\le C_m/\sqrt L.
\]
目标带与 \(t\) 之比在依赖 \(m\) 的负紧段中，故 L1 的常数对 \(r\) 一致。去掉均值两侧共 \(2c_m\sqrt L\) 长度的 \(\mu\) 段后仍留固定正质量，因而 \((\log H_r)''=\operatorname{Var}_{\nu_s} V\ge c'_m/L\)。

以半开单位格覆盖 \(rB+2bR/L\le V\le Km\)，整格有 \(V\ge rB+bR/L\)，格数 \(O(mL)\)。每格的 \((\log\nu_s(J))''\le 1/(4L^2)-c'_m/L\)。沿 [Windows (12)](Windows.md) 的最大点切线积分，每格 \(\int_R^{2R}\nu_s(J)\,ds\le C_m\)，总和至少 \(R/2\)。删去积分低于 \(c_m R/L\) 的格后至少余 \(c'_mR\) 格，每格在某个 \(s\) 有 \(\nu_s(J)\ge c_m/L\)。逐格撤回用
\[
\begin{aligned}
 \#J &= H_r(s)\int_J e^{(L-s)V}\,d\nu_s,\\
 p_r(J)&= \frac{H_r(s)}{Z(t,1)}\int_J e^{-sV}\,d\nu_s .
\end{aligned}
\]
首式利用 \(s\le L/4\) 和 (A5) 留出 \(3bR/4\) 的指数，再吸收 \(O_m(\log L)\)。次式使用 \(V\le 2Km\)，得 (A1)。

## 二　首指数的另一条证明

这一步可独立替换 Windows (4)–(11)。只用 [Heat (13)–(16)](Heat.md) 的矩阵表示与 [L4](Negative.md)。仍以 \(m\) 固定。沿任意反例列取子列，沿用 Heat 的 \(H_n,J_n,K_n,\sigma_n,\ell_n,U_n\)。记 \(\tau_n(C)=\operatorname{Tr}\sigma_n C\)，\(D_n=aI-H_n(0)\succeq0\)。有 \(\|D_n\|\to0,\ \tau_n(D_n)\le(\log d)/T\)。若 \(u\downarrow0,\ u\sqrt L\to\infty\)，取任意固定 \(M>0\)，令 \(Q=I-MuU_n\)，则
\[
 \begin{aligned}
 A(1-u)&\ge
 \frac{\tau_n(QH_n(-u)Q)}{\tau_n(Q^2)}-O(u^4)\\
 &\ge a-u\ell_n+u^2
   [2M\tau_n(U_n^2)+\tfrac12\tau_n(K_n)+o(1)].
 \end{aligned} \tag{A6}
\]
第一行用实轴最大特征值和四阶配对。减去 \((a-u\ell_n)I\) 后首项为 \(-D_n\)。因 \(D_n\) 与 \(\sigma_n\) 对易，\(\tau_n(QD_nQ)=O_M(1/T)+O_M(u^2\|D_n\|)=o(u^2)\)。一次项为 \(-uU_n\)，\(\tau_n(U_n)=0\)，左右各产生一份 \(Mu^2\tau_n(U_n^2)\)。分母为 \(1+O_M(u^2)\)。

若 \(\tau_n(U_n^2)\) 的极限为正，先取 \(M\) 足够大使方括号下极限严格正。若极限为零，\(\operatorname{Ran}\sigma\subset\ker(H'(0)-\ell I)\)。因 \(\ell\le-1/(3m)\)，L4 及 Heat 的压缩特征值论证给 \(\lim\tau_n(K_n)>0\)。又 \(-\ell_n=BL/T+O_m(1/\sqrt L)\)，故
\[
 A(1-u)\ge a+B(L/T)u+c_m u^2
 \quad(A_m/\sqrt L\le u\le 1/4).
 \tag{A7}
\]
为说明一致性，若在任何 \((0,\rho_m]\) 的所述下截段都取不到正常数，可逐 \(k\) 取任意晚层，\(k/\sqrt L\le u\le 1/k\)，使二次余量除 \(u^2\) 小于 \(1/k\)，与 (A6) 矛盾。再由 \(A(1-u)\) 关于 \(u\) 的凸性将 \(\rho_m\) 处的割线延至 \(1/4\)，缩小 \(c_m\) 即可。乘 \(T\) 得 (A3)。这里的 \(M\) 仅为变分参数。

## 三　放宽概率后，计重可超过任意预设的固定倍数

另给任意固定 \(M\ge1\)，记
\[
       N=M[1+r(1+B)],\qquad
       \eta=\min(1,r_0)/(128M).
\]
则在同一 \(t=rT\) 换轴谱中有至少 \(c_{m,M}L\) 个互不交宽一窗，逐窗
\[
 J\subset[-C_M mL,-NL],\qquad
 \#J\ge X^N,\qquad p_r(J)\ge X^{-C_Mm}.
 \tag{A8}
\]
这里 \(C_M\) 也依赖倍率紧段。比如 \(M=2\) 时 \(N\ge 2+8r/3\)。这一版只用 [H7](Bands.md) 的单调性和 (A3)，不要求另选 \(q\) 有正下端的层。

确实 \(A\) 凸，故 \(TA(1/2)\ge 2TA(3/4)-Ta\ge(1+B/2)L-O_m(1)\)。由 \(q\le a\) 和 \(x(A(x)-qx)\) 非增，对 \(x\in[\eta/2,\eta]\) 有
\[
 xTA(x)\ge \tfrac12 T(A(1/2)-q/2)
        \ge (1+B)L/4-O_m(1)\ge (1+B)L/5 .
\]
所以 \(tA(x)\ge12NL\)，用 \(r(1+B)/\min(1,r_0)\ge[1+r(1+B)]/2\)。反向用同一单调性，
\[
 A(2x)\le A(x)/2+3qx/2\le 3A(x)/4
\]
（充分晚有 \(q/A(x)\le 6x\)）。在 \(P_x(j)=e^{x\mu}/Z(t,x)\) 下，
\[
 P_x\{\mu\ge-2NL\}
 \le e^{2xNL}\frac{Z(t,2x)}{Z(t,x)}
 \le e^{2xNL}(Xe^{-tA(x)}+C_{m,M}e^{-tA(x)/4})=o(1).
\]
在固定 \(x\) 紧段上 \(Z(t,x/2)\le X+e^{C_Mt}\) 对晚层一致，故 \(P_x\{\mu<-K_MmL\}=o(1)\)，\(K_M\) 足够大。由 L1，带内各宽一窗 \(P_x(J)\le C_{m,M}/\sqrt L\)。与 §一相同，\(\operatorname{Var}_{P_x}\mu\ge c_{m,M}L\)，每格 \((\log P_x(J))''\le 1/4-c_{m,M}L\)，对 \(x\in[\eta/2,\eta]\) 的积分至多 \(C_{m,M}/L\)。整格覆盖目标带，删去积分低于 \(c_{m,M}/L\) 的格，总积分仍有固定正下端。至少 \(c'_{m,M} L\) 格各在某个 \(x\) 有 \(P_x(J)\ge c_{m,M}/L\)。于是 \(\#J\ge P_x(J)Z(t,x)\ge c_{m,M}X^{12N}/L\)，撤回一时用 \(\inf J\ge -K_MmL-1\) 即得 (A8)。

(A8) 的计重指数可预定，原热概率只给 \(X^{-O_M(m)}\)。没有同时取得 (A1) 的较高原概率、独立于 \(m\) 的窗数系数、或 \(r=1\) 时在 \(X^{-o(1)}\) 原概率下一致超过 \(4/3\) 的固定正增益。所有能量均在各自换轴谱读取，没有全零动量附加结论。

## 四　对原稿的核查

* [OB3](Axis.md) 与 [Heat (13)](Heat.md) 的穿越处取非正导数，网格只作差商转回。空间步 \(1/(T\sqrt X)\)、时间步 \(1/\sqrt X\) 给总误差 \(O(T^2/\sqrt X)\)。峰头恒等式 \(T E_\pi\lambda=\log U-H(\pi)\) 带负号，故熵下端中 \(H(\pi)\) 的系数为 \(-1/6\)。
* Heat (14) 把 \(w(1-w)(T\ell_n)^2\) 与 \((wT\ell_n)^2\) 相减，残项 \(w(1-2w)(T\ell_n)^2\) 由 \(w=1/2+O(e^{-cT})\) 吸收。(16) 对热权将要消失的列也有效，因为 \(T/(1+T|\lambda_i-\lambda_j|)\to\infty\)。此处用整簇趋同，不能只保留非消失热权的根。
* Windows (4)–(5) 用正的辅助概率表。实段差商的 \(O_m(L^{-2/3}\log L)\) 一阶误差足够小。撤回计重时要保留 \(H_r(s)\) 或原稿的 \(e^{F(s)}\)。只撤回概率再估单根权会损失 \(O(mR)\) 的指数。负窗稿 H2 本身更换了截面。
* 在指定文件中未发现上述推导的实质错误。L4 的仿射根排除依赖同序比较，L9 的竖段依赖次调和上端。这里把原文引用的 A277、P3、R2、PK11 当作既有输入，没有重查冻结库、验证普通全尾 S1 或排除堆积反设。

合并前三条本地检查均通过，命令为 `python3 -IB cross.py`、`python3 -IB first.py`、`python3 -IB band.py`。独立用有理数核对 (N4) 二阶矩及卷积端点幂，取 \(k=1,\ldots,12\) 和 \(z/\rho=0,1/3,7/4,127/64\) 共 48 组。另在 峰窗独核 二项表中固定 \(X=8^n\)，把活动部分的阶数换成 \(rn\)，取 \(n=256,1024,4096,16384\)，\(r=1/4,1/2,1,3/2,3\)。在 \(rn/2+\lfloor\sqrt L/4\rfloor<j\le rn/2+\lfloor\sqrt L/2\rfloor\) 共 435 格，以整数核对 \(4^{rn+j}\binom{rn}j\ge2^{4rn+\lfloor\sqrt L/8\rfloor}\) 及 \(n^2\binom{rn}j\ge2^{rn}\)。这些仅为有限标量校验。
