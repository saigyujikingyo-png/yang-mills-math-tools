# 同一批真盒的对数收益到 \(c\beta^{1/4}\)

2026-12-17，EZ50–57。用 [EZ41](LOCAL.md) 替换 [EZ28](BOX.md)，再按 [IR63–64](../physical-inner167/README.md) 对跨缝项分摊。下文是独立选表的加强版。同一张表上的 KL 与方差在全部宽度都用统一常数。要保 \(CR/L\) 的原逐场振幅上界可取 [EZ40](BOX.md) 的任意固定宽度版本。此处在精确振幅中留下 \(q/L\)，另外给出带 \(\log X\) 的纤维平方控制。

取任一二幂 \(1\le q\le c_0\beta^{1/4}\)，\(c_0>0\) 足够小。把 [EZ17](TABLE.md) 的同一批 \(z_j\) 作五轮重抽，记全平移平均为 \(v_j\)，如 EZ39 过最后平台。用 \(e=e_j,\ A=e/L^2,\ B=A/\log X\)。有
\[
 \boxed{\begin{aligned}
 &\|v_j-z_j\|^2\le C A q^2,\quad
     \|{\cal D}v_j\|^2\le C B,\quad
   \operatorname{osc}_{D_R(x)}v_j\le C(R+q)/L,\\
 &\|Q_{D_R(x)}v_j\|^2\le C e(R/L)^6
      \left({\bf1}_{R\le q}/\log X+{\bf1}_{R>q}\right),
                  \qquad 1\le R\le L/16.
 \end{aligned}}\tag{EZ50}
\]
常数不依赖 \(q,L,\beta,X\)。EZ39–40 中全部误差、梯度、KL、方差、支撑和逐号结论照取 \(R_\circ=q\)，常数也对 \(q\) 一致。EZ39 第二行振幅改为 \(C_p(R+q)/L\)。任何固定 \(q\) 当然恢复 \(C_q R/L\)。先选有限前缀和 \(X\) 再加细格，可要求 \(\log X\le\sqrt\beta\)。

## 1　尺度和掩码

取 EZ41 的 \(\eta_0\) 为整个构造的统一阈值，记为 \(\eta\)。先定 [EZ30](BOX.md) 的 \(K\)，使下述各固定倍数 \(q\) 盒的例外概率均为 \(o(B/L^4)\)，用 RD19 的 \(C_m q^4\) 项最后缩小 \(c_0\)。按 RD21–24 选固定 \(H\)，使对每个本轮二幂 \(Q\) 及网心 \(y\)，
\[
 d_y=D_{HQ}(y),\quad
 \mathcal C_y=\{E_{4Q}(y)\ge\eta/4,\ E_{2HQ}(y)\le 2K\},\qquad
 P_{d_y}{\bf1}_{\mathcal C_y}\le e^{-c\beta}.
 \tag{EZ51}
\]
若需在 RD21 以 \(2Q\) 为基准，则在此重命名其外倍率的两倍为 \(H\)。所有倍率先固定，最后才定 \(c_0\)。

仍用 EZ37 的几何。取 \(r_4=q\)，按 \(a=4,\ldots,0\) 倒推，每轮 \(Q=Q_a\) 为不小于 \(\max(16,8r_a)\) 的最小二幂，若 \(a>0\)，取 \(r_{a-1}=10HQ_a\)。取 \(M_a=4HQ_a+10\)。所以各轮所有长度均在 \(q\) 的固定倍数内，包括最初的格段长度。原句“本轮中心”仍指离本轮长方体壁至少 \(M_a\) 的全部格点，但在其中只取极大 \(Q\)-分离网 \(\mathcal Z_D\) 做检测。每个中心到本块某网心至多 \(Q\)，每块网心数有固定上端。

在 EZ32 用 \(a_y=\alpha(A_y)\psi(E_{2HQ}(y))\)，\(\alpha,\psi\) 阈值不变，\(A_y\) 以基点距 \(y\) 在 \(3Q\) 内权一、\(4Q\) 外权零、其间线性下降的面权加总 \(k_p\)。这些量只读 \(D\)，且 \(a_y>0\Rightarrow\mathcal C_y\)。有 \(|d A_y|^2\le C A_y\)，因每张面至多四边、每边六面、逐面 \(|d_e k_p|^2\le2k_p\)。同理作用帽的导数在过渡区有界。故 \(|dh|\le C,\ P_D h^2\le 2\delta^2\) 的常数对 \(q\) 一致。

每轮前后的 \(g\) 在半径与 \(q\) 可比的盒上逐位置满足 \(\|Q_{D_{C q}(x)}g\|^2\le C' A q^6/L^4\)，因为每轮最多向外扩大固定倍数 \(q\)，对 EZ26 只有固定倍数损失。全体长方体数至多 \(C L^4/q^4\)，故
\[
 \sum_D\|Q_Dg\|^2\le C A q^2,\qquad
 \|\mathcal K g-g\|^2\le C A q^2,\quad
 \|{\cal D}\mathcal K g\|^2\le
    2\|{\cal D}g\|^2+C(\beta^{-1}+\beta q^3\delta)A q^2\le C' B .
 \tag{EZ52}
\]
按 EZ33 逐边，外部共面边数为 \(O(q^3)\)。末式逐轮归纳，只需 \(q^2\log X\le C\beta\)。EZ50 的全宽度振幅及 \(R>q\) 的方差已得，大于 \(L/32\) 的盒另用距离回到 EZ26。

## 2　新位置的全部目标宽度

本轮目标在 \(P_a\) 上同时做到
\[
                \sum_{x\in P_a}\|Q_{D_r(x)}g'\|^2\le C B r^6
                          \quad(1\le r\le r_a),
     \qquad g'=\mathcal K g .
 \tag{EZ53}
\]
对本轮中心 \(x\)，取覆盖它的 \(y\)，\(d=D_r(x)\)。EZ34 的低区改为两场 \(E_{4r}(x)\le2\eta\)，用 EZ41。每根内边至多给 \(Cr^4\) 个中心计数，乘 \(Cr^2\) 和 EZ52 给 \(CBr^6\)。这里仍可先对每个 \(x\) 略去其它核，合计 \({\cal D}K_Dg\) 的本块内边平方只需 EZ52 的内边估计。

若 \(E_{4r}(x;U)>2\eta\)，则 \(A_y(U)>2\eta\)，除大作用帽例外，\(h(U)=1\)。若 \(h(V)<1\)，则 \(A_y(V)<\eta\)。触及 \(d\) 的面在 \(A_y\) 中权皆为一，故 \(S_d(U)-S_d(V)>\eta\)。在 \(S_d(U)\le K\) 内，此条件事件仍有一致 \(e^{-c'\beta}\) 上端。直接按 [RD22–23](../physical-rings166/DISTANCE.md) 取 \(\lambda=\eta/(2(K+\eta))\)，得指数
\(-\beta\eta/2+C_{\eta,K} r^4+Cr^3\log\beta\)，足够小 \(c_0\) 即可。每块至多 \(Cq^4\) 个中心，EZ34 剩余项至多 \(C e^{-c'\beta}A q^6=o(B)\)。于是本轮中心的 EZ53 对每个 \(r\le r_a\) 成立，没有按宽度求和。

## 3　旧位置跨缝，不能把小宽换成大宽后直接求和

令 \(P=P_{a-1}\)，假设上轮 EZ53 对 \(g\) 成立。固定 \(r\le r_a\) 与 \(x\in P\)，沿 EZ36，近块个数有固定上端，\(G=G_D\) 取本块中心半径 \(C_*q\) 的盒，含所有近块及 \(d\)。末行总平方至多 \(C\delta^2 A q^6\)，第一项迭代回 \(\sum_{x\in P}\|Q_d g\|^2\le C B r^6\)。中项若某个 \(a_y\) 因 \(d\) 而变，\(x\) 离本块壁至少 \(HQ\)，故此时只有一个近块，EZ36 中 \(f=g\)。

记 \(\mathcal Y\) 为有可能在上述旧位置的 \(d\) 上变化的全部网心，连同所属块作为指标。对这些 \(y\) 有
\[
 \begin{aligned}
 \sum_{y\in\mathcal Y}\|Q_{d_y}g\|^2 &\le C B q^2,\\
 \sum_{y\in\mathcal Y}E_\rho{\bf1}_{\mathcal C_y}|g-P_{G_D}g|^2
                                  &\le C B q^2 .
 \end{aligned}\tag{EZ54}
\]
证明第一行，给每个 \(y\) 选一处 \(x\in P\) 且 \({\rm dist}(x,y)\le2HQ+r+2\)。以 \(x\) 为心半径 \(q\) 内的 \(P\) 仍有至少 \(c q^4\) 个点。逐轴看，原先距分点 \(>b_{a-1}\) 的坐标至少有一侧 \(q\) 步仍满足它，原先在带内的坐标可任取，两分点间有充分余量。每个这样的 \(x'\) 都有 \(d_y\subseteq D_{r_{a-1}}(x')\)，而一个 \(x'\) 只会被有界多个 \(y\) 使用。取这些点的平均，按上轮 EZ53 在 \(r_{a-1}\asymp q\) 的上端，得 \(C q^{-4}B q^6\)。第二行如 EZ36，额外只需 \(C e^{-c\beta} A q^2\)。

若 \(r\ge c_1 Q\)，其中 \(c_1>0\) 足够小且固定，每个 \(y\) 至多给 \(C r^4\) 个 \(x\) 使用。按 EZ36 将 \(g\) 移至该网心活跃的一场，再用 EZ54，得 \(C B q^2r^4\le C' B r^6\)。

若 \(r<c_1 Q\)，令 \(t=(r/Q)^2\)。与 [IR63](../physical-inner167/README.md) 相同，给任意外场有
\[
 P_d\{S_d-\inf S_d\ge t,\ S_d\le K\}
 \le \exp[-\beta t/2+C_K r^4(1+\log(Q/r))+C r^3\log\beta]
 \le e^{-c_2\sqrt\beta}.
 \tag{EZ55}
\]
这里 \(Q\le C c_0\beta^{1/4}\)，先缩小 \(c_0\) 控 \(Q^4/\beta\) 项，再令 \(Q^3\log\beta/\beta\) 小。除去帽例外。若两场 \(|\Delta S_d|\ge t\)，将 \(g\) 移至作用较大一场，加减 \(P_d g\)，按 EZ55 付
\(C\|Q_dg\|^2+C e^{-c_2\sqrt\beta}\|Q_{G_D}g\|^2\)，对 \(x\in P\) 求和足够。

否则将作用较大者记作 \(U\)，把中项 \(g\) 也移到此场。所有帽权恒一。每个相关 \(A_y\) 在触及 \(d\) 的面上权差至多 \(C r/Q\)。故
\[
 |\Delta A_y|\le t+2CK r/Q\le\eta/4,\qquad
 |\Delta h|^2\le C (r/Q)^2 S_d(U)
     \sum_{y:\,a_y\ {\rm 读到}\ d}{\bf1}_{\mathcal C_y(U)} .
 \tag{EZ56}
\]
后一项用 \(|\Delta S_d|^2\le t S_d(U)\)、\(S_d(V)\le S_d(U)\le K\)、网心数有界。变化的网心在至少一场上 \(A_y>\eta/2\)，故在 \(U\) 上 \(E_{4Q}>\eta/4\)。每个 \(y\) 固定后，给全部可用 \(x\) 的 \(S_{D_r(x)}(U)\) 之和至多 \(C K r^4\)，因为每张面只计 \(Cr^4\) 次，相关区域在固定倍数 \(Q\) 的盒内，超出 \(K\) 已按 EZ30 排除。按 EZ54，合计至多 \(C(r/Q)^2 r^4 B q^2\le C' B r^6\)。上述移根只另付 \(\sum_{x\in P}\|Q_dg\|^2\)。这证旧位置的 EZ53 和五轮归纳。

## 4　归一和同一条路径

在 \(P_4\) 得到 EZ53 后，平均所有平移并按 Jensen 除以 \(L^4\)，即得 EZ50。EZ39 的条件 KL 证明中，用
\(E_\rho(\operatorname{osc}_{D_R(x)}v_j)^8\le C e_j((R+C q)/L)^8\)。
\(R\le q\) 时 \(q^8\log X=o(L^2)\) 足够，\(q<R\le L/32\) 同原式。更宽的盒原端点变动概率 \(O(e_j q^2/L^2)\)，其二点熵上端仍 \(O(e_j)\)。所以 EZ39–40 的声称全部成立。每个 \(\lambda>0\) 和每个 \(R\le q\)，两份真条件根还有
\[
 \Pr_\rho(|w_j(U)-w_j(V)|>\lambda)
           \le C e_j(R/L)^6/(\lambda^2\log X).
\]
这用的是平均平方，逐场振幅见 EZ50。

写 \(Z_*=XL^2\)。在同一保留正号、同一支撑 \(S_j\) 上，对给定原扩散时长 \(s\) 和预定真盒重抽序列，起点 \(U\) 的全过程留存概率记 \(P_j(U)\)。按 [FO22–24](../physical-fisher159/README.md) 的反向迭代，
\[
 \boxed{\quad E_{\xi_j}[-\log P_j(U)]\le
 \frac{C_\omega}X\left[
 \frac{s/L^2+\sum_{R_k\le q}(R_k/L)^6}{\log X}
                 +\sum_{R_k>q}(R_k/L)^6\right] .
 \quad}\tag{EZ57}
\]
无共面的盒并按条件积熵张量化，连续监督可取稠密时刻。若正比例 \(G_j\) 真起点上末端返回 \(S_j\) 的概率至多 \(C/X\)，左侧至少 \(c\log X\)，因为在 \(G_j\) 上 \(\xi_j\) 正是 \(\rho/\alpha_j\)。全用 \(R_k\le q\) 时，\(s/L^2+\sum (R_k/L)^6\ge c_\omega X(\log X)^2\)。这是同一平台的真盒检验，热宽和辅助扩散时间没有互相代换。

