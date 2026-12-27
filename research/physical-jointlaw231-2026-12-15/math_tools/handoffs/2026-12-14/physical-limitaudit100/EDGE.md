# 指数体积以前的谱底及模长梯度

沿用 [NEUMANN](NEUMANN.md) 的记号。普通周期 Wilson 律，最短周期至少
\(4\sqrt\beta\)，或在固定 \(\beta\) 下由这样的周期律取热力学弱极限。
在固定有界盒结论之外，这里允许整个周期格、其子域的 Dirichlet 实现，或无限格的有限子域。
整个周期格不要求周期比例有界。\(V\) 表示所测顶点数，\(H=d_U^*d_U\)。
在子域取零延拓，所有标量差 \(d_0\) 用相同边界。

**结论二。** 对每个固定 \(0<\delta<\min(1,m)\)，有 \(c_\delta,C_\delta>0\)，
对充分大的 \(\beta\)，在概率至少 \(1-C_\delta V e^{-c_\delta\beta^2}\) 的同一事件上，
对所有向量成立
\[
 \boxed{\quad
 \langle u,Hu\rangle\ge(1-\delta)\|d_0 |u|\|^2
                   +\frac{m-\delta}{\beta}\|u\|^2 .\quad}           \tag{E1}
\]
对每个 Casimir 特征空间分别应用，可加和得到相应的矩阵势下界，
梯度改用各子向量的模长。共同不动块直接保留自由能量。
这里的常数 \(m\) 来自条件积分，证明 (E1) 无需假定 (20)。

## 1　宏观盒中坏点的比例

先定 \(a<m\)、\(\theta>0\)、\(\alpha>0\)，只需考虑 \(a>0,0<\theta,\alpha<1\)。
把格子分为各边长介于 \(s=\lfloor\alpha\sqrt\beta\rfloor\) 和 \(2s\) 的矩形 \(Q\)。
在无限格可取边长 \(s\) 的正方盒。周期格逐轴把余数摊入整段即可。
在各 \(Q\) 中排满边长 \(q\) 的固定小盒，剩下贴边的 \(O(qs^3)\) 个点也算坏点。
凡 \(\beta\lambda_B^N\le a\) 的小盒全部顶点均坏。
称坏点占比超过 \(\theta\) 的 \(Q\) 为例外盒，则可依次先取 \(q\) 充分大再取
\(\beta\) 充分大，使
\[
                      \Pr(Q\ {\rm 例外})\le C e^{-c\beta^2}.       \tag{E2}
\]

这里给出并界细节。固定小盒内，粗面指 \(\sqrt{2s(U_p)}>\beta^{-1/4}\)
的面，\(s(U_p)\) 是单面作用，不是分盒长度。
对 \(j\) 张指定的不同面同时粗糙的概率至多 \(e^{-c\sqrt\beta j}\)。
可直接用 [TRANSFER (3)](../../2026-12-12/variance69/TRANSFER.md) 取参数一半。
另一证明是先取至少 \(j/6\) 张同向面，用
[COMPACT (3)](../../2026-12-13/physical-orbit98/COMPACT.md)，
所得 \(\beta^{O(j)}\) 被指数项吸收。

以小盒序号各坐标的奇偶分成 16 类。
对同一类中 \(k\) 只指定小盒，其涉及的面集互不相交，
给定所有这些小盒内部边以外的链接后，内部边律分解为条件乘积。
若 \(k\) 只全坏，则至少半数含粗面，或至少半数满足 (N1) 的交事件。
给任意 \(p>0\)，由 (N1) 先选 \(q\) 后选 \(\beta\)，
后半类的指定 \(j\) 只交事件概率至多 \(p^j\)。
前半类的指定 \(j\) 只先选每盒一张粗面，至多 \((C q^4 e^{-c\sqrt\beta})^j\)，
同样小于 \(p^j\)。所以 \(k\) 只全坏的概率至多 \(2^{k+1}p^{k/2}\)。
若共有 \(n\asymp s^4/q^4\) 只小盒，例外盒中至少有一类含 \(\theta n/32\)
只坏盒，因剩余贴边比例趋零。所有子集至多 \(2^n\) 个。
先令 \(p\) 相对 \(\theta\) 足够小，给 \(C e^{-c n}\)，即 (E2)。
没有对相邻小盒的原律作独立假设。

## 2　保留下来的梯度

令 \(f_x=|u_x|\)，写 \(u_x=f_x w_x\)，零点上任取单位 \(w_x\)。
逐边有恒等式
\[
   |R(U_{xy})u_y-u_x|^2
       =|f_y-f_x|^2+f_x f_y |R(U_{xy})w_y-w_x|^2 .
\]
每只好小盒的角向项求和至少为 \((a/\beta)|B|\min_B f^2\)，
因 \(w|_B\) 的范数平方为 \(|B|\)。任意 \(0<\eta<1\) 有
\[
  |B|\min_B f^2\ge (1-\eta)\sum_B f^2-C_{q,\eta}\|d_{0,B} f\|^2 .
\]
可从最小点逐点作路径望远镜，再用平方的 Young 不等式。
在非例外 \(Q\) 中，由减均值和矩形 Poincaré，
\[
       \sum_{\text{坏点}\cap Q} f^2
            \le 2\theta\sum_Q f^2+C s^2\|d_{0,Q} f\|^2 .
\]
Poincaré 常数 \(C s^2\) 可逐轴用区间第一非零 Neumann 根得到。
记 \(\chi\) 为所有例外 \(Q\) 的顶点指示。相加即得逐场式
\[
 \langle u,Hu\rangle\ge
   (1-C_{q,\eta}a/\beta-Ca\alpha^2)\|d_0 f\|^2
   +\frac{a(1-\eta)(1-2\theta)}{\beta}\|u\|^2
   -\frac{a}{\beta}\|\chi u\|^2 .                                  \tag{E3}
\]
先选 \(a\) 靠近 \(m\) 及 \(\eta,\theta\) 够小，使中间系数分子至少 \(m-\delta\)。
再选小 \(\alpha\)，最后按 (E2) 固定 \(q\) 并增大 \(\beta\)，梯度系数至少 \(1-\delta\)。
凡接触被测区域的宏观盒都非例外时，末项为零。至多 \(V\) 只需并界，证明 (E1)。
无限格的 (E3) 先对有限支撑成立，由有界性延拓到全部 \(\ell^2\)。
零延拓向量在小盒内外均按上述恒等式取 \(w_x\)，无边界漏项。

## 3　取限次序和三个推论

1. 若 \(\log V=o(\beta^2)\)，各周期除以 \(\sqrt\beta\) 趋无穷且被测区域
   含边长除以 \(\sqrt\beta\) 趋无穷的方盒，则
   \[
                       \beta\lambda_1(H)\to m
                          \quad\text{依概率}.                       \tag{E4}
   \]
   下端由 (E1)。上端只须在内含的边长 \(A\sqrt\beta\) 的盒上用
   [LIMIT (20)](../physical-holonomy99/LIMIT.md)，先固定 \(A\) 取格极限，
   再令 \(A\to\infty\)。整周期盒也可用同一零延拓变分向量。
   同样证明任意固定 \(k\) 的 \(\beta\lambda_k\to m\)。
   调用 (20) 时，奇周期先用 [AUDIT §2](AUDIT.md) 的补证。
   对固定 \(\beta\) 的周期热力学弱极限可作有限盒对角逼近。
   在对数裸轨道的固定物理体积中，\(\log V=O(\beta)\) 满足下端要求。
2. 对边长在 \(\sqrt\beta\) 量级的固定 Dirichlet 矩形，(E1) 连同
   自由第一根给 \(\beta\lambda_1\ge m-\delta+(1-\delta)\beta\lambda_{1,0}\)，
   失败概率 \(C_\delta V e^{-c_\delta\beta^2}\)。
   令 \(\delta\downarrow0\) 独立复核 (20) 的第一根下端。模长不能保持向量正交，
   因而这条短证不单独给出高根的连续重数。
3. 在无限格可令分盒原点带独立均匀余类，使 \((U,\chi)\) 平移平稳。
   若 \(P_E={\bf1}_{[0,E]}(H)\)，则 \(E\le(m-2\delta)/\beta\) 时，
   按 (E3)，\(P_E\chi P_E\succeq(\delta/a)P_E\)。
   记 \(N_\beta(E)=\mathbf E\,\operatorname{tr}P_E(0,0)\)，按格点计全颜色。
   由平移协变和非负求和，
   \[
      \mathbf E\operatorname{tr}(P_E\chi P_E)(0,0)
           =\mathbf E[\chi(0)\operatorname{tr}P_E(0,0)] .
   \]
   逐场 \(P_E\preceq e\,e^{-H/E}\)，由自由热核支配，
   \(\operatorname{tr}P_E(0,0)\le C_D E^2\) 于 \(0<E\le1\)。
   合并 (E2) 即有 \(N_\beta(E)\le C_\delta E^2 e^{-c_\delta\beta^2}\)。
   更深的尾与反向下界见 [RARE](RARE.md)。

(E1) 的高概率事件随被测体积增长。固定 \(\beta\) 后把体积无限放大，
不能把 (E1) 的势保留成全空间逐场正下界。
