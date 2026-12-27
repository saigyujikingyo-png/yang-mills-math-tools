# 第 136 轮　奇热权的方向、整圆热浴与两张片的最后重抽

2026-12-16。沿用 [UW1–6](../physical-surgery134/WINDOW.md)、[VI1–27](../physical-visible135/README.md) 和 [T1–32](../physical-torus135/README.md)。有限格部分直接用一只普通 Wilson 圆。应用部分保留 **P1b 的反设**。结论给反向测试，尚未从原历史证明测试所需的混合上端。

## 结果和入口

取同层固定空间或一根移动长轴。下文分别有 \(\kappa=1,L^2\)，普通长为 \(R\) 的圆有 \(K_R\sim h\to\infty\)，纵半移奇热权 \(M_R\asymp\kappa=o(h)\)。记 \(p=\kappa/h\)。圆有 \(\ell\) 个时间格步，每步物理时长 \(\Delta=R/\ell\)。单边热浴每根正向原边速率一，含时间边。**物理时间**和**热浴的采样时间**分开计。

* 给同一只普通圆上两张对径片，预测半弧中点的一个向量。预测 \(G\) 的范数至多一，\(E\|G\|^2\asymp p\)，但在任何一个单位方向上二矩至多 \(2/K_R\)。只用该圆的三片律即可校准内积。按 \(\|G\|^2\) 接受一份真实场，整条物理时间路径落在同一单片稀有集上的条件概率趋一。这里可同时保留所有原时间层。
* 在同一圆的整场上，存在一张概率 \(\asymp p\) 的集合 \(\mathcal S\)。杀死离开 \(\mathcal S\) 的热浴，仍有纵半移奇的慢方向。对 VI4 的任意对称谱带，给定任意小的固定 \(\delta>0\)，可将其中除至多 \(\delta\kappa\) 个以外的维数送进同一只热浴的 \([0,C_\delta/\ell^2]\) 窗，保留平移和中心角色。可对所有这些方向用同一支撑。固定 \(A>0\)，平衡起点后整个采样区间 \([0,A\ell^2]\) 都在 \(\mathcal S\) 的概率至少 \(c_Ap\)。整场热浴和两带上的试函数见 §3–4。
* **只算单边更新的反查。** 两条链从独立的普通场出发。对径两张空间片中每根边最后一次更新时，将第一条链的新值也填入第二条。其余时候任取逐步耦合。只计这些复制步，令 \(F,G'\) 为两份更新前的六钉合力，\(X\) 为新值，\(\Phi\) 为单边对数配分量。对每个 \(0<\eta<1\)，坏列要求
  \[
   \Pr\!\left\{\sum_{\rm 复制}
       [(F-G')\cdot X-\Phi(F)+\Phi(G')]\ge(1-\eta)\log h\right\}
       \ \ge\ c_A\,\kappa/h .                                      \tag{MX1}
  \]
  可以做任何固定顺序的一遍和倒序一遍，重复 \(\lfloor A\ell^2\rfloor\) 次，也可用速率一的连续钟。更短的试验甚至允许任意预定次序且只有各边的更新总次数上限，见 §5。可把左边的和换成只读 \(F,G'\) 的正代价。试验不需要算中点预测、稀有名单、热浴本征根或任何给墙的配分量。只比两份场有没有同时进稀有集，通常只能收 \(\log(h/\kappa)\)。MX1 还用了两份**方向**碰巧吻合的上端。利用点规和三位平坦中心，§5.5 可以先免费配齐每片一棵树，随后只为其余边的轨道条件律计费。
* §6 处理不切奇偶的正能量窗。这里改用四段真实弧和有限个普通圆，测试下端按 \(\log(h/\kappa)\) 计。对 [T4](../physical-torus135/README.md) 的全零行，§6 给出平移闭合版本。§7 再给一个**只在普通圆上采样**的反查。§7.4 还将整批测试放到同一只普通圆的有限组片位上。无缝全零行测试允许任意顺序、各边总更新次数至多 \(c\ell^2/L^2\)，要求最后两片的代价超过 \(0.97\log h\) 的概率至少为 \(c'L/h\)。按方向和奇偶分组往返时，§7.5 可用 \(c\ell^2/\log(2+L)\) 次往返。
* **一份场也能验。** §8 让第二链从第一链的四分之一平移像出发。各边至多更新 \(r_*\) 次时，MX42 将门槛换成 \(\log(\ell/\sqrt{r_*})-C\)。若冻结两张对径片向内各一格的两张墙，其余边可预热任意久，门槛为 \(\log\ell-C\)。MX48–49 还给出**不做更新、不算配分量**的版本。直接在同一份场上改接两层时空面，检查八种中心号的最小面权代价。MX51 要求同一份场中占固定比例的许多位置同时达标。

[第 109 轮 B10–11](../../2026-12-14/physical-bath109/ODD.md) 和 [第 111 轮 C3–4](../physical-cut111/README.md) 已在固定空间给出一根奇读数的同阶传播。本页增加保重数的压缩、共享稀有支撑及单边似然反查。后者借用 [QH13–17](../physical-cut132/README.md) 的复制方法，目标是两份连续向量的配对。无需存在可逐个认出的热标签。

### 量词

固定四维基本表示 \(SU(2)\) 的普通各向同性 Wilson 历史，完整 Gauss 热表、真实平移、整数重数、共同四体积减法、[普通 S1 全尾](../physical-spectra116/RECORDS.md) 和[指定相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。反设无严格初值且有 \(X_n\to\infty,\ c_n\to0\) 的列。以 [S133.4](../physical-spectral133/README.md) 的内部层 \(m\) 为单位，移动盒用 \((L,Y,Z)\)，固定 \(Y,Z>0\)，\(L\to\infty,\ L\sqrt{c_n+1/X_n}\to0\)。每个物理前缀先布置形状、时长、分母、精度与整除，按原提取加细、扩外盒，随后才在相容物理表内送层和长度。以下可令 \(\ell\) 为 64 的倍数。所有真实时间核取整格步。小量相对于 \(p\)、\(p/K_R\) 或给定的正数作比较时，均先在固定前缀取足精度。这里没有把一条随格距改变形状的单独对角线当成物理表。

记共同减法最高指数为 \(a\)，\(T_t\) 为首根归一的正时间核，实自伴、正半定且逐点非负，非零谱 \(e^{-tE_i}\)，\(E_i\ge0\)。\(T=T_\Delta\)。取 \(U\) 为第一空间轴真实半周期平移，\(P_\pm=(1\pm U)/2\)，
\[
 D_t=P_-T_t,\quad B_t=P_+T_t,\quad K_t=\operatorname{Tr}T_t,\quad
 M_t=\operatorname{Tr}D_t,\quad K=K_R,\quad
 g^2(x)=T_R(x,x)/K,\qquad d\mu=g^2dx .
\]
\(dx\) 是概率 Haar。普通整圆律为 \(\rho\)，\(X_j\) 表示第 \(j\) 格的空间片。依 VI2–4，对本文各固定正时距有
\[
 e^{at}K_t=h+O_t(\kappa),\qquad M_t\asymp_t\kappa,\qquad
 \epsilon=a+\kappa/h\longrightarrow0,\qquad K_t/h=1+O_t(\epsilon).
                                                                    \tag{MX2}
\]
在有限原格可直接按固定余量使用这些热迹比较。若只用不涉及共同减法的第一种试验，\(\epsilon\) 的取法也可改为 \(1-K_{4R}/K_{R/64}+M_{R/64}/K_{R/64}\)，由迹比与 MX2 同阶。有限格的 \(K\) 由对径联合概率逐点开根的算子范数平方取倒数得到。\(M_R/K\) 等于该概率与其第二端半移后的概率的亲和度亏量的一半。故 MX1 可直接用 \(\log K\) 和 \(M_R/K\) 作两轴。

## 1　从奇片到保重数的两片预测

令 \(s=R/2,\ d=\ell/8\)，取奇实正交热基 \(\psi_i\)，写 \(w_i=e^{-sE_i}\)，\(u_b(x)=\sqrt{D_b(x,x)}\)。零热根略去。定义
\[
 v(x)=\frac{(\sqrt{w_i}\psi_i(x))_{i\ {\rm 奇}}}{u_s(x)},\qquad
 R_j=E_\rho[v(X_0)\mid X_{-j},X_j],\quad d\le j\le 2d,\qquad
 G=R_{2d}.                                                        \tag{MX3}
\]
零行填零。此处 \(R_j\) 是随机向量。允许在整套公式中把 \(v\) 投到某个对称奇谱带 \(W\)，\(G,R_j\) 同取投影。各向量的逐点范数至多一。点规作用不改向量，半移使它变号。同时平移或中心作用在向量上是对应的实正交表示。

**不选基的测法。** 对径联合律相对 \(dx\,dy\) 的逐点平方根是 \(A(x,y)=T_s(x,y)/\sqrt K\)。用 \(A_-=(A-UA)/2\)，两中片的内积核恰为
\[
              \langle v(x),v(y)\rangle
             =\frac{A_-(x,y)}{\sqrt{A_-(x,x)A_-(y,y)}} .
\]
对两份三片表各自给两端后，独立抽一个中点，平均此核即得两端预测之间的内积。有限格上 \(A\) 用连续核版本，亦可用 \(A_-\) 的正算子平方根的行内积来读对角。此处校准用真片，未先商掉独立中心位。以下无需假定有限样本能精确还原这些表。

### 1.1　二矩的上端和总量的下端

对任意实奇片 \(f\) 且 \(\|f(x)\|\le1\)，只要求它取值于一个实 Hilbert 空间。写 \(b=j\Delta\)，\(M_f\) 为向量乘法。相应的预测为
\[
 R_j(x,y)=\mathcal J_b(x,y)/T_{2b}(x,y),\qquad
 \mathcal J_b=D_bM_f B_b+B_b M_fD_b .
\]
因 \(f\) 交换两字符，这正是 \(T_bM_fT_b\)。分母严格正。正半定性给 \(|D_b(x,y)|\le u_b(x)u_b(y)\)，且 \(B_b u_b=T_bu_b\)。故
\[
 \|\mathcal J_b(x,y)\|\le
 u_b(x)(T_bu_b)(y)+(T_bu_b)(x)u_b(y),\qquad
 K E_\rho\|R_j\|^2\le K E_\rho\|R_j\|\le 2M_b .                  \tag{MX4}
\]
后式把真实联合密度 \(T_{2b}T_{R-2b}/K\) 乘在预测上，只余 \(T_{R-2b}\) 与第一式配对。此为 [S2](../physical-arc110/SIGNS.md) 的向量形式。

对 \(G\) 的两端，两个半圆在给定后内部独立且互为反射，中点的条件平均相同。于是对奇标量 \(f\)
\[
 K E_\rho G_f^2=\iint f(x)f(y)T_s(x,y)^2dx\,dy
             =2\iint f(x) f(y) D_s(x,y)T_s(x,y)dx\,dy .           \tag{MX5}
\]
逐点平方展开后，含两个 \(D_s\) 或没有 \(D_s\) 的项对一端半移积分为零。取 MX3 的全部方向，\(\langle v(x),v(y)\rangle=D_s(x,y)/(u_s(x)u_s(y))\)。Cauchy 给
\[
 K E_\rho\|G\|^2=2\iint T_s\frac{[D_s(x,y)]^2}{u_s(x)u_s(y)}
      \ \ge\ \frac{2(\iint T_s D_s)^2}{\langle u_s,T_su_s\rangle}
      \ \ge\ 2M_R^2/M_s .                                       \tag{MX6}
\]
方括号取逐点平方。核零行处按零计。\(\iint T_s D_s=M_R\) 用算子迹。

令 \(\mathcal J z(x)=z(x)v(x)\)，此处 \(v\) 用全奇表，\(\mathcal J\) 在奇正热根空间上等距。记 \(\Psi c=\sum c_i\psi_i\)，\(W_s=\operatorname{diag} w_i\)。将 MX5 用在 \(f=c\cdot v\) 并极化，得
\[
 \boxed{\quad
 \Sigma=E_\rho GG^*=\frac2K W_s^{1/2}
     \Psi^*\mathcal J^*(T_s\otimes I)\mathcal J\Psi W_s^{1/2},
                 \qquad 0\preceq\Sigma\preceq 2I/K .\quad}        \tag{MX7}
\]
矩阵限制到任意列时只压缩左右端，\(\mathcal J\) 中的归一行仍用全表。由于 \(u_s=0\) 处所有奇基向量均消失，等距陈述无例外。于是独立两份 \(G,G'\) 满足 \(E\langle G,G'\rangle^2=\operatorname{Tr}\Sigma^2\lesssim p/K\)。在同一份样本上 \(E\|G\|^2\asymp p\)。这两个量之间的倍率是后面 \(\log h\) 的来源。

### 1.2　窄动量带也能保留几乎所有维数

在真格取奇谱带 \(W\subset\mathbf1_{[0,E_*]}(E)\)，\(E_*<\infty\) 固定，秩 \(k\)，与热算子及所需对称性相容。令 \(w_*=e^{-sE_*}\)。写 \(C_t\) 为 \(\mathcal J^*(T_t\otimes I)\mathcal J\) 在该带上的压缩。对 \(N=s/\Delta\)，有
\[
 \boxed{\quad
 \sum_{\lambda\in\operatorname{spec} C_s}(1-\lambda^{1/N})
       \le\operatorname{Tr}_W(I-C_\Delta)
       \le\frac{2}{w_*}(M_s-M_{s+\Delta}) .
 \quad}                                                         \tag{MX8}
\]
每个本征值计整份重数。第一步在 \(C_s\) 的单位本征向量送到 \(\mathcal J\) 后，对真一步的谱用 \(x^N\) 凸性。第二步中 \(w_*\operatorname{Tr}_W(I-C_\Delta)\) 至多是全部奇基向量按 \(w_i\) 计的亏量，因为 \(I-\mathcal J^*(T\otimes I)\mathcal J\) 非负。逐点写 \(c(x,y)=\langle v(x),v(y)\rangle\)。这份加权亏量恰为
\[
 M_s-\iint T(x,y)u_s(x)u_s(y)c(x,y)^2\,dx\,dy
    \ \le\ M_s-2M_{s+\Delta}+\langle u_s,T u_s\rangle .
\]
这里用 \(c^2\ge2c-1\) 及真一步核非负。末项至多 \(M_s\)。没有逐点假设 \(\mathcal J\) 与热核可交换。

给定 \(A_0>0,\ N\ge A_0\)，有
\[
 \#\{\operatorname{spec}\Sigma_W < 2w_*e^{-A_0}/K\}
 \le \frac{4s}{A_0 w_*}\sum_{i\ {\rm 奇}} E_i e^{-sE_i}
 \le \frac{8}{e A_0 w_*}M_{s/2}.                                \tag{MX9}
\]
确实 \(1-e^{-A_0/N}\ge A_0/(2N)\)，再用 MX8。左右乘 \(W_s^{1/2}\) 的下端由极小极大给出。沿 MX2 若 \(k\gtrsim\kappa\)，任意预定 \(\delta>0\) 都可先取 \(A_0\) 足够大，使至多 \(\delta\kappa\) 维的二矩小于 \(c_\delta/K\)。这是总维数误差，不能称为每个整数标记各损失同一比例。

固定空间可取 VI2 中的低奇根或含它的固定带。移动长盒按 VI4 取 \(p_1<|2\pi M/L|<p_2\)、\(M\) 奇、两个旁观标记为零和该文的固定正能量内窗。纳入共轭对后 \(cL^2\le k\le CL^2\)。每个固定物理前缀先在严格内窗用正测试函数确定下端，再按 [DL3](../physical-dilation134/README.md) 及相容提取保有足额的真实正根。可以只用有限平移子群的相应角色，子群随前缀加密，含真半移，区分所有此处所列的整数。到原格的交织结论只认实际保留的群。若上游只给有限子群的角色，不能把其余同余根也指定为选定的整数。

## 2　一张名单覆盖预测两端和整条物理圆

这里直接给一张可供 MX3 使用的集合。它也可与[本轮全裸步驻留](../physical-stay136/README.md)的集合取并，下文的漏量只会下降。先固定 \(0<\gamma<1\)。有一张中心、平移、点规均不变的单片集 \(H\)，令 \(\mathcal A_H\) 表示每个原时间片均落在 \(H\)，则
\[
 \boxed{\quad
 \mu(H)\lesssim\epsilon^{1-\gamma},\qquad
 E_\rho[\|G\|;\mathcal A_H^c]\lesssim p\epsilon^\gamma,\qquad
 \sup_{d\le j\le2d}E_\rho[\|R_j\|;\mathcal A_H^c]
                       \lesssim p\epsilon^{\gamma/2} .
 \quad}                                                          \tag{MX10}
\]
这三式同用一份原场，且后两式对 MX4 中的全部有界奇读数成立。第一份预测可按 \(\|G\|^2\) 接受，接受率 \(\asymp p\)，条件例外率 \(O(\epsilon^\gamma)\)。MX9 中 \(k\gtrsim\kappa\) 的投影版本同样适用。

### 2.1　正向传播的上端

写 \(b_0=R/16,\ u=u_{b_0}/\sqrt{M_{b_0}}\)，故 \(\|u\|_2=1\)。有
\[
 \langle g,u\rangle\lesssim\sqrt\epsilon,\qquad
 \sup_{0\le i\le 2\ell}\|(I-T^i)g\|\lesssim\sqrt\epsilon .         \tag{MX11}
\]
第一式按 [VI5、VI27](../physical-visible135/README.md) 取 \(v=b_0/4\)，在 \(D_{b_0/2}=D_v^2\) 上用行二范的积分三角不等式，得到
\[
 \langle g,u\rangle\le
    \||D_v|_{\rm pt}g\|_2\,\sqrt{M_{2v}/M_{b_0}} .
\]
VI5 的右边为 \(O(\sqrt\epsilon)\)。具体地 \(g_v^2=T_v(x,x)/K_v\)，对角序给 \(\|g-g_v\|^2\le2(1-\sqrt{K_R/K_v})\)，两核 \(T_v,UT_v\) 的最小值与 \(g_v\) 配对至少为 \((K_{2v}-2M_{2v})/K_v\)。第二式由
\(\langle g,T_t g\rangle\ge K_{R+t}/K_R\) 和谱收缩。这个下端把 \(T_R(x,y)\le K_R g(x)g(y)\) 乘 \(T_t(x,y)\) 积分即得。

取 \(m_0=\ell/32\)，用非负函数
\[
 G_0=\frac1\ell\sum_{i=0}^{\ell-1}T^i g,\qquad
 V=\frac1{m_0}\sum_{i=0}^{\ell+m_0-1}T^i u .
\]
为避免混淆，\(G_0\) 是参考单片振幅，\(G\) 是 MX3 的两端向量。由 MX11
\[
 \|G_0-g\|\lesssim\sqrt\epsilon,\quad
 \|(I-T)G_0\|\lesssim\sqrt\epsilon/\ell,\quad
 \|V\|\le33,\quad \langle G_0,V\rangle\lesssim\sqrt\epsilon .
\]
关键是一次把所有 \(b\in[R/8,R/4]\) 和 \(0\le k\le\ell\) 压住。对 \(0\le i<m_0\)，逐点核非负和向量三角不等式给
\[
 T^i u_{b_0}\ge u_{b_0+2i\Delta}\ge u_b,\qquad
                   T^k u_b\le \sqrt{M_{b_0}}\,V .                \tag{MX12}
\]
第二式把第一式再传播 \(k\) 步、对 \(i\) 平均。第一式只在奇行上按指数传播，\(T^i\) 保正。没有对普通热对角开根后的函数假定超调和性。

取 \(\lambda=\epsilon^{\gamma-1/2}\)，\(H=\{V>\lambda G_0\}\)。由
\[
  \mu(H)\le2\|g-G_0\|^2+2\lambda^{-1}\langle G_0,V\rangle
\]
得到第一项。若还要同时捕获整个奇窗内任一单位向量，可并上 [VI6](../physical-visible135/README.md) 取 \(v=R/64,\ \zeta=\epsilon^\gamma\) 的集合，第一项不变到常数倍。

### 2.2　对首达时刻只付一次

令 \(S=1_H,\ C=1-S\) 为乘法算子，\(T_{H,k}=(ST)^k S\) 保留起终点及中间全部 \(k+1\) 张片。原真格展开第一次落入补集，得到
\[
 T^k-T_{H,k}=\sum_{i=0}^k(ST)^i C T^{k-i},\qquad
 \sum_{i=0}^k(ST)^i C G_0
      \le G_0+\sum_{i=0}^k(ST)^iS|(T-I)G_0| .
\]
后一式由 \(CG_0=(I-ST)G_0+S(T-I)G_0\) 望远镜相消，末端非负。给任一 \(w\ge0\)，只要 \(\|w\|\lesssim\sqrt\kappa\) 且 \(\langle G_0,w\rangle\lesssim\sqrt{\kappa\epsilon}\)，即有
\[
 0\le\langle w,(T^k-T_{H,k})u_b\rangle
 \le\lambda\sqrt{M_{b_0}}\big(\langle w,G_0\rangle+
        (k+1)\|w\|\|(T-I)G_0\|\big)
 \lesssim\kappa\epsilon^\gamma .                                  \tag{MX13}
\]
这里 \(b,k\) 同 MX12。特别 \(w=T_bu_b\) 合格，由 MX11 和 \(u_b\le u_{b_0}\) 得出。若在这里对 \(w\) 仅用二范估计，将丢掉 \(\sqrt\epsilon\) 一项。

### 2.3　两条弧的真实分母

写 \(L_1=T_{2b},\,L_2=T_{R-2b}\)，相应的全步保留核为 \(L_i^H\)，\(\Delta_i=L_i-L_i^H\ge0\) 逐点。两弧都在名单内的联合子密度是 \(L_1^H L_2^H/K\)，此处逐点相乘。由 MX4 和 MX13，
\[
 \iint\Delta_i\|\mathcal J_b\|\lesssim\kappa\epsilon^\gamma,\qquad
 K E_\rho[\|R_j\|;\mathcal A_H^c]\le
        \iint(\Delta_2+L_2\,\Delta_1/L_1)\|\mathcal J_b\| .
\]
在对径 \(L_1=L_2\) 时这就给出 MX10 中项。其余取
\(c=e^{-a(R-4b)}\)。在 MX2 的物理前缀上，
\[
 \|L_2-cL_1\|_{\rm HS}^2\lesssim\kappa,\qquad
 \iint(\Delta_1\|\mathcal J_b\|/L_1)^2
                       \le\iint\Delta_1\|\mathcal J_b\|.
\]
第一式将两核补回共同减法，两个时间均在 \([R/4,3R/4]\)。逐根两指数之差的绝对值至多是该段端点之差的绝对值。端点的平方和只用 \(R/2,R,3R/2\) 三只迹，主项 \(h\) 抵消。第二式用 \(\Delta_1,\|\mathcal J_b\|\le L_1\)。Cauchy 给 MX10 末项。这样可对随细格增加的全部半宽取上确界，无需逐个半宽取原限。

## 3　把一段半宽的预测平均，用到真正的条件热浴

在普通圆的四维全部边上用 [B1](../../2026-12-14/physical-bath109/CHAIN.md) 的表。写
\[
 \mathscr L=\sum_D c_D Q_D,\qquad
 Q_D=I-E_\rho[\cdot\mid U_{D^c}],\qquad
 b_*=1+\max_{D\ {\rm 表内或单边}}\sum_{D'\sim D}c_{D'} .
\]
此处 \(U_{D^c}\) 是补场，和半移 \(U\) 分开。相碰指共享边或有一张基本面同时碰二者。每块起点时间在 \(w\) 个相邻层，\(b_*=O(1)\)，每物理前缀 \(\ell/w\to\infty\)。可取单边每根速率一，此时 \(w=1,\ b_*\le20\)。也可取全部平移的 \(w^4\) 立方出边每块速率 \(w^{-4}\)，或连续 \(w\) 层的全空间出边每块速率 \(1/w\)。按所用表重新计相碰速率和。记 \(\mathscr E(f)=\langle f,\mathscr L f\rangle\)，向量费用为各坐标之和。

令
\[
 N_0=\lfloor d/(2w)\rfloor,\qquad
 j_i=d+(2i-1)w,\quad 1\le i\le N_0,\qquad
 Z=\frac1{N_0}\sum_i R_{j_i}.
\]
这里只读两条带里的成对空间片。\(d\le j_i-w<j_i<j_i+w\le2d\)。给时间弧 \((-j,j)\) 外的全部原边，包括端片、删去该弧各跳时间边后，\(v(X_0)\) 的条件平均正好是 \(R_j\)。这来自真实 Wilson 面的分隔。于是这些条件平均按 \(j\) 构成递减信息的鞅，且
\[
 E_\rho[G Z^*]=E_\rho[GG^*]=\Sigma,\qquad
 E_\rho\|Z\|^2\le E_\rho\|Z\|\le 2M_{R/8}/K .                    \tag{MX14}
\]

### 3.1　一次平滑即可

冻结组 \(\mathsf E\) 取时刻 \(\pm j_i\) 的空间片，另一组 \(\mathsf O\) 取 \(\pm(d+2i w),\ 0\le i\le N_0\) 的空间片。各组的条件期望记为 \(P_{\mathsf E},P_{\mathsf O}\)。给 \(\mathsf O\) 后，决定不同 \(R_{j_i}\) 的内部真桥相互独立。只冻结空间边，各跳时间边都留在各自的真桥内。因此
\[
 \begin{split}
 \|(I-P_{\mathsf O}) Z\|_2^2
 &=N_0^{-2}\sum_i\|(I-P_{\mathsf O})R_{j_i}\|_2^2\\
 &\le N_0^{-2}\sum_i\|R_{j_i}-R_{j_i+w}\|_2^2
 \le N_0^{-2}\|R_d\|_2^2 .
 \end{split}                                                     \tag{MX15}
\]
首行无交叉项。每个 \(R_{j_i+w}\) 均是 \(\mathsf O\) 的函数。末式用每项等于 \(\|R_{j_i}\|_2^2-\|R_{j_i+w}\|_2^2\) 且半宽小段不交。沿任一固定向量取分量也成立。

每个块最多碰一个分点空间片，分给冻结组与其不交的一组。两种都可时用固定优先级。两组各在未冻结边上再加总速率至多 \(1/2\) 的正单边重抽，得到 \(\mathscr L_{\mathsf E},\mathscr L_{\mathsf O}\)，核投影恰为上述两条件期望。理由是有限格上密度严格正与积 Haar 等价。令
\[
             Y=(I+\mathscr L_{\mathsf O}/b_*)^{-1} Z .
\]
它是平衡 Markov 平均，保点态范数上端和一范上端。由 [B2](../../2026-12-14/physical-bath109/CHAIN.md)
\[
 \boxed{\quad
 \|Y-Z\|^2\le\|R_d\|^2/N_0^2,\qquad
 \mathscr E(Y)\le b_*\,\|R_d\|^2/(2N_0^2) .
 \quad}                                                          \tag{MX16}
\]
这里和下文无下标的整场函数范数指 \(L^2(\rho)\)。为核对应用，\(\mathscr L_{\mathsf E} Z=0\)。两不相碰块的 \(Q_D,Q_{D'}\) 交换，交叉项非负。其余项按相碰率和用 Cauchy，故 \(\langle\mathscr L_{\mathsf E}Y,\mathscr L_{\mathsf O}Y\rangle\) 至少为两能量几何平均乘 \(-b_*\)。把 \(Z=Y+\mathscr L_{\mathsf O}Y/b_*\) 代入 \(\langle\mathscr L_{\mathsf E}Y,Z\rangle=0\)，前组能量至多后组。后组用 \(t/(1+t/b_*)^2\le b_*1_{t>0}/4\)，亏量用 MX15。因为 \(\mathsf O\) 包含最外和最内端片，\(Y\) 只读 \(d\le |j|\le d+2N_0w\) 两带内的原场，时间边按两带各自内部的跳数计。即使某块在空间中绕满，给固定端片后仍按不同时间段分解。

### 3.2　共享支撑，保留近全维数

以下先用 MX3 全奇向量做 \(G,Z,Y\)。设
\[
 \mathcal S=\{\|Y\|>\theta\},\qquad
 V_\theta=(1-\theta/\|Y\|)_+Y ,
\]
零行约定为零。取足够小的固定 \(\theta>0\)。向量径向截断为 1-Lipschitz，因它是到闭球的投影残差，或按两向量夹角直接展开差的平方。条件方差是独立两次重抽的平方差的一半，故
\[
 \begin{aligned}
 \mathscr E(V_\theta)&\le C b_*p/N_0^2,&
 \|V_\theta-Z\|^2&\le Cp(\theta+N_0^{-2}),\\
 c p\le\rho(\mathcal S)&\le C p/\theta,&
 \rho(\mathcal S\setminus\mathcal A_H)
       &\le Cp(\epsilon^{\gamma/2}/\theta+1/(\theta^2N_0^2)).
 \end{aligned}                                                    \tag{MX17}
\]
上行用 \(\|Y-V_\theta\|^2\le\theta E\|Y\|\)。MX6、MX14 给 \(\|Z\|^2\gtrsim p\)，故 \(\|V_\theta\|^2\gtrsim p\) 给支撑下端。末项分别检查 \(\|Z\|>\theta/2\) 和 \(\|Y-Z\|>\theta/2\)，用 MX10、MX16。未把稀有单片的普通概率当成 \(O(p)\)。

若热浴表保留所需空间平移，分组和补速率也如此选取。固定边集重抽和点规、平坦中心相容。故 \(Y,V_\theta\) 都与空间平移和中心交织，\(\mathcal S\) 保持这些作用。把 \(\mathscr L\) 压到支撑在 \(\mathcal S\) 上的函数，记
\(\mathscr L^{\mathcal S}=1_{\mathcal S}\mathscr L1_{\mathcal S}\)，只在该子空间内取谱。跳出即杀死，未重新归一每次更新。

对 §1.2 的带 \(W\) 及任意小的固定 \(\delta>0\)，可先选 \(\theta=\theta_\delta>0\)，再选与层无关的 \(\Lambda_\delta<\infty\)。存在 \(W'\subset W\)，使
\[
 \boxed{\quad
 \dim W'\ge k-\delta\kappa,\qquad
 \|\mathbf1_{[0,\Lambda_\delta/N_0^2]}(\mathscr L^{\mathcal S})
               1_{\mathcal S}(a'\cdot G)\|^2
       \ge c_\delta |a'|^2/K\quad(a'\in W').
 \quad}                                                          \tag{MX18}
\]
同一结论在左边改用 \(\mathscr L\) 并去掉 \(1_{\mathcal S}\) 也成立。两种投影分别证明。用 \(\mathscr L\) 时不要求其本征函数自身有小支撑。

证明先在 \(W\) 上用 MX9 令 \(\|a'\cdot G\|^2\ge c|a'|^2/K\) 失去至多 \(\delta\kappa/4\) 维。按下列三个非负二次型各自删去大于所示门槛的谱子空间，再取交。写下的门槛对应单位 \(a'\)。
\[
 \|a'\cdot(V_\theta-Z)\|^2\le c/(4K),\qquad
 \|a'\cdot V_\theta\|^2\le C_\delta/K,\qquad
 \mathscr E(a'\cdot V_\theta)\le C_\delta/(K N_0^2).
\]
迹上端分别是 \(Cp(\theta+N_0^{-2}), Cp, C b_*p/N_0^2\)。故先取 \(\theta\) 小、\(C_\delta\) 大，原格充分细，每项至多再删 \(\delta\kappa/4\) 维。由 MX14，留下的方向满足
\(\langle a'\cdot G,a'\cdot V_\theta\rangle\ge\|a'\cdot G\|^2/2\)。配对第二端的高窗平方范数至多 \(C_\delta/(K\Lambda_\delta)\)。用 MX7，先取 \(\Lambda_\delta\) 大到高窗配对至多 \(c/(4K)\)，余下用 Cauchy 即得 MX18。支撑版使用同一试函数，能量恰相同。所有二次型都与所取群对易，故 \(W'\) 可取为不变子空间。再复化即在实际角色内给出单射。特别，横向两标记为零、纵标记为所选奇整数的慢方向在长盒有 \(\gtrsim L^2\) 维，和全偶的热浴慢方向分开。

### 3.3　对整个采样区间的要求

取 \(t=A N_0^2\)，\(A>0\) 固定。每个给定有限格上更新总率有限。将每次重抽限制在 \(\mathcal S\) 再用 Poisson 展开，得到杀死过程半群 \(e^{-t\mathscr L^{\mathcal S}}\)。因 \(\|V_\theta(\omega)\|\le1_{\mathcal S}(\omega)\)，谱 Jensen 给
\[
 \begin{split}
 \Pr_\rho\{\omega_v\in\mathcal S,\ 0\le v\le t\}
 &\ge \langle V_\theta,e^{-t\mathscr L^{\mathcal S}} V_\theta\rangle\\
 &\ge\|V_\theta\|^2
       \exp[-t\mathscr E(V_\theta)/\|V_\theta\|^2]\ \ge c_A p .
 \end{split}                                                      \tag{MX19}
\]
结合 MX17、平稳性和 Markov 不等式，以上事件还可同时要求
\[
 \frac1t\int_0^t 1_{\mathcal A_H}(\omega_v)\,dv
                            \ge1-\epsilon^{\gamma/4}
\]
以及任意固定多个预定采样时刻均在 \(\mathcal A_H\)，仅损失 \(o(p)\)。这里 \(\mathcal A_H\) 在每份样本里要求全部 \(\ell\) 张原片。没有宣称对不可数个采样时刻均无例外。

## 4　任意固定扩散时间的配对

单边重抽取 \(w=1,\ N_0\asymp\ell\)。更一般的 B1 表可沿用 \(N_0\) 计时。对 \(F=G\) 和 \(Y\) 已得
\[
 \|F\|_\infty,\|Y\|_\infty\le1,\quad
 E_\rho(\|F\|+\|Y\|)\le C p,\quad
 \langle F,Y\rangle\ge c p,\quad
 \mathscr E(Y)\le C p/N_0^2.                                     \tag{MX20}
\]
中间下端来自 MX6、MX14、MX16。取 MX9 中 \(k\gtrsim\kappa\) 的投影时仍成立，常数可依 \(E_*\) 和秩下端。以下推导也允许在有限个几何间抽签后固定几何，内积用各自原律作加权和。

记 \(\mathcal P\) 为从起点到终点的真实热浴算子。以下情形都有
\[
 \boxed{\quad E\langle F(\omega_0),F(\omega_{\rm 终})\rangle
              =\langle F,\mathcal P F\rangle\ge c_A p.\quad}       \tag{MX21}
\]

1. 连续钟 \(\mathcal P=e^{-t\mathscr L}\)，\(0\le t\le A N_0^2\)。令 \(P\) 为 \([0,\Lambda/N_0^2]\) 的热浴投影。因 \(\|(1-P)Y\|^2\le Cp/\Lambda\)，选固定大 \(\Lambda\)，MX20 给 \(\|PF\|^2\ge c' p\)。用 \(e^{-A\Lambda}\) 作低窗下端。
2. 每根原边顺序重抽一遍，再按倒序一遍，照样重复 \(n\le A\ell^2\) 次。允许每遍按预定重数 \(r=O(1)\) 访问各边。记一遍投影积为 \(W=P_q\cdots P_1\)，\(P_i=I-Q_{e_i}\)，故一次往返 \(P_*=W^*W\)。令 \(Y_i=P_iY_{i-1},Y_0=Y\)。有
   \[
    \begin{aligned}
    D&=\|Y\|^2-\|WY\|^2=\sum_i\|Y_{i-1}-Y_i\|^2,\\
    D&\le 2\langle Y,Y-WY\rangle
      =2\sum_i\langle Q_{e_i}Y,Y_{i-1}-Y_i\rangle
      \le2\sqrt{r\mathscr E(Y)D}.
    \end{aligned}
   \]
   所以 \(\langle Y,(I-P_*)Y\rangle\le4r\mathscr E(Y)\)。重复第一步，改用 \(I-P_*\) 的窗，内因子 \((1-\Lambda/N_0^2)^n\) 有固定正下端。无需假定顺序扫描本身自伴。预定次序可以依格变化。

还可用任意一张预定的不对称表。只要每根边的总次数不超过 \(\alpha\ell^2\)，\(\alpha>0\) 为足够小的固定常数，就有
\[
             E\langle Y(\omega_0),F(\omega_{\rm 终})\rangle
                           \ge c' p .                             \tag{MX22}
\]
确实，按实际算子乘积从右到左把投影逐个施于 \(F\)，得到 \(F_i\)。利用 \(F_{i-1}-F_i\) 属于相应残差空间，得
\[
 |\langle Y,F-\mathcal P F\rangle|
 \le(\alpha\ell^2\mathscr E(Y))^{1/2}
       \left(\sum_i\|F_{i-1}-F_i\|^2\right)^{1/2}
 \le C\sqrt\alpha\,p .
\]
此处故意将受控能量放在起点 \(Y\) 上。不能以 \(\|F\|_\infty\le1\) 代替末项里的 \(\|F\|=O(\sqrt p)\)。

在 MX21 或 MX22 令 \(V\) 为所用起点读数。存在固定 \(\delta_0,c_0>0\) 使
\[
 \Pr\{\langle V(\omega_0),F(\omega_{\rm 终})\rangle>\delta_0\}
     \ge c_0p,\qquad
 \Pr\{\|V(\omega_0)\|>\delta_0\}\le C_{\delta_0}p .               \tag{MX23}
\]
小正配对的期望至多
\(\sqrt{\delta_0}\,E\sqrt{\|V(\omega_0)\|\|F(\omega_{\rm 终})\|}
 \le C\sqrt{\delta_0}p\)，故能取固定门槛。负部可丢。第一事件上的两份真实原场还可同时要求 \(\mathcal A_H\)，只付 \(o(p)\)。对 \(G\) 用 MX10，对 \(Y\) 用 MX17 的同一上端取 \(\theta=\delta_0\)。若只读配对事件的概率而不作单边更新比较，MX23 本身就是一项两端读数的反向判据。

## 5　最后两片的逐边似然

### 5.1　两条链的原格实验

以下用基本表示 \(SU(2)=S^3\)，概率 Haar，面半迹为实部，Wilson 权 \(e^{\beta\sum\operatorname{Re}P}\)，每轴至少四格。取 MX21 或 MX22 的一套更新表。第一、第二链从同一普通四维圆的**两份独立真场**出发。只标出终点读数 \(F=G\) 的两张对径空间片。对标出片内每根正向空间边，预先标记它的最后一次更新。连续钟先抽整张时钟表。任一标出边未更新时，本次不作达标断言。若 \(t=A\ell^2\)，未更新齐全的概率至多两片总边数乘 \(e^{-t}\)，每物理前缀为 \(o_{\rm orig}(1)\)。对确定表要求标出边均更新过。表本身不依赖场值。

实验律 \(\mathbb P\) 如下。
* 未标记的更新，给定表和联合过去，任选两条链正规单边核的耦合。允许共享随机数或根据已见数据改变耦合。每条边缘始终取自己现态的单边核。
* 标记的更新，按第一条链的单边核抽一次，同时填入两条链。这会改变第二条链的律。第一条始终按原热浴前进。

在证明用的 \(\mathbb Q\) 下，仅在标记步改用第二条链的单边核抽一次，也同时填入两条。非标记步在同一历史处使用相同的条件程序。于是 \(\mathbb Q\) 下第二链始终真实，给定第一链起点和表后，第二链终点仍为独立平衡场。理由是仅给联合过去，其第二边缘已是自身的更新核，对第一链所有后续变量可逐步积分。复制齐全时，两链的终点在标出片上相同，这在两种律下都成立。比较律中若在标记步独立抽两次，连续群上的路径密度比就不成立。

第 \(i\) 根单边取单位四元数 \(x\)，给其余边的六条同向三边旁路记作 \(s_j\)。该边的条件核和对数配分量为
\[
  K_F(dx)=e^{F\cdot x-\Phi(F)}dx,\qquad F=\beta\sum_{j=1}^6s_j,\qquad
  \Phi(F)=\log\left(\frac2\pi\int_{-1}^1
                       e^{|F|z}\sqrt{1-z^2}\,dz\right).
\]
本小节在单边核里 \(F\) 表示合力，带整场自变量的 \(F(\omega)\) 仍为终点读数。记 \(G'\) 是另一链的合力。令
\[
 \begin{split}
 \mathcal L&=\log\frac{d\mathbb P}{d\mathbb Q}
     =\sum_{\rm 复制}[(F-G')\cdot x-\Phi(F)+\Phi(G')],\\
 \mathcal C_\xi&=\sum_{\rm 复制}
   \frac{\Phi(F+\xi(F-G'))-(1+\xi)\Phi(F)+\xi\Phi(G')}
        {\xi(1+\xi)},\qquad 0<\xi\le1,\\
 \mathcal C&=\frac12\sum_{\rm 复制}|F-G'|^2
 \min\left\{\frac14,\left(\min_{|s|\le1}|F+s(G'-F)|\right)^{-1}\right\}.
 \end{split}                                                     \tag{MX24}
\]
分母为零时取 \(1/4\)。\(\mathcal C_\xi\le\mathcal C\)，可用 [QH17 的径向上端](../physical-cut132/README.md) 再减小。\(\mathcal C_\xi\) 和 \(\mathcal C\) 都非负。具体地 \(\nabla^2\Phi(F)\) 的算子范数至多 \(\min(1/4,1/|F|)\)。沿轴坐标 \(z\) 取均值 \(m(r)\)，\(r=|F|\)，分部积分给 \(m(r)/r=(1-E z^2)/3\)。\(E z^2\) 关于 \(r\ge0\) 非减，因为导数是 \(|z|^2\) 和 \(|z|\tanh(r|z|)\) 的协方差。故三个横向根 \(m(r)/r\) 从 \(1/4\) 非增，且大于等于纵向根 \(m'(r)\)。对 MX24 的两边差分应用此曲率上端即可。这里保留越过 \(F\) 的延长段。逐步在 \(K_F\) 下积分还给
\[
 E_{\mathbb P}\left[
 e^{\xi(\mathcal L-(1+\xi)\mathcal C_\xi)}
          \mid\text{起点两场和时钟表}\right]=1.                 \tag{MX25}
\]
初始场的采样、复制以外的更新和更新次序均不进入和式。未要求实际模拟 \(\mathbb Q\)。

### 5.2　保留 \(\kappa\) 个方向带来的差别

令 \(\mathcal D\) 为刷新齐全且
\(\langle V(\omega_0),F(\omega'_{\rm 终})\rangle>\delta_0\)，撇号指第二条链。按 MX23 和复制，
\(\mathbb P(\mathcal D)\ge c_0 p-o_{\rm orig}(1)\)。按独立性和 MX7，
\[
 \mathbb Q(\mathcal D)
 \le\delta_0^{-2}\operatorname{Tr}
          ((E_\rho VV^*)\Sigma)\le C p/K .                         \tag{MX26}
\]
对 \(\mathcal D\)，起点必有 \(\|V(\omega_0)\|>\delta_0\)。由换测度及 MX25，对任意 \(z>0\)
\[
 \boxed{\begin{aligned}
 \mathbb P(\mathcal D,\ \mathcal L<\log K-z)&\le Cp e^{-z},\\
 \mathbb P(\mathcal D,\ \mathcal L>(1+\xi)\mathcal C_\xi+z)
                                          &\le Cp e^{-\xi z}.
 \end{aligned}}                                                   \tag{MX27}
\]
第二行若忘掉先按起点条件化，将丢掉 \(p\)。因此 MX1 对任意 \(0<\eta<1\) 成立，也可用 \(\mathcal C_\xi\) 或 \(\mathcal C\) 代替其中的和，先固定 \(0<\xi\le\eta/4\)。若直接使用 \(K\)，第一行给 \(\log K-C_0\) 的门槛，取足够大常数 \(C_0\) 即可。取 \(\xi=1/\sqrt{\log K}\)，两项余量分别取固定大常数和该常数乘 \(\sqrt{\log K}\)，还可在 \(\mathcal C\) 上取 \(\log K-C_1\sqrt{\log K}\)。这些下端都允许同时要求第一条真实链的起点和终点各自满足全步事件 \(\mathcal A_H\)。

**反向使用。** 只要找到一套允许的耦合和次序、一列相容的形状，以及某个固定 \(0<\eta<1\)，在同一内层坏列上有
\[
       \liminf_m\ \underline{\lim}_{\rm orig}
       \frac h\kappa\,\mathbb P\{\mathcal C\ge(1-\eta)\log h\}=0, \tag{MX28}
\]
便否定该坏列。也可验 \(\mathcal L\) 或上述 \(\mathcal C_\xi\)。一个更强的充分条件是对某个 \(q>1\)，条件下的 \(\underline{\lim}_{\rm orig} E_{\mathbb P}e^{q\mathcal C}\) 沿内层子列有界，取 \(q(1-\eta)>1\) 后用 Markov 即可。这里只测试两片的最后更新，所有预热步的差异不直接收费。反过来，只证 \(\mathcal C=O_{\Pr}(1)\) 仍可能在概率 \(\kappa/h\) 的场上有很大尾巴。MX28 不能由紧性直接推出。

### 5.3　保留共同偶信息的一种反查

也可从同一真场和它的半移像出发，复制规则不变。选 MX21 中与半移交换的连续热浴，固定 \(t=A\ell^2\)。两条链仍使用同一份原边时钟表，平均掉时钟后，第二链在 \(\mathbb Q\) 下给起点的分布恰为真实热浴从半移像出发的分布。于是
\[
 E_{\mathbb P}\langle G(\omega_0),G(\omega'_{\rm 终})\rangle
   -E_{\mathbb Q}\langle G(\omega_0),G(\omega'_{\rm 终})\rangle
                   \ge 2c_A p-o_{\rm orig}(1).
\]
第一项用复制齐全，第二项用半移奇性。取 \(D_0=\{\|G(\omega_0)\|>\delta\}\)，固定小 \(\delta\)。在 \(D_0^c\) 两边平均损失至多 \(C\sqrt\delta\,p+o_{\rm orig}(1)\)，由 MX4 和 Cauchy 得出。故对某常数 \(c'_A>0\)
\[
                  \mathbb P(\mathcal C>c'_A,\ D_0)\ge c'_A p .   \tag{MX29}
\]
证明用 \(D_0\) 下归一化的两路径律。它们对上述有界测试的期望有固定差，故 TV 至少为某个 \(v_A>0\)。现在把实验停在下一次复制会使 \(\mathcal C>\zeta\) 之**前**。停下的路径 KL 至多 \(\zeta\)，由真实单边 KL 的二阶上端和链式法则。两停下律的 TV 至多 \(\sqrt{\zeta/2}\)。这一上端可把 KL 按达 TV 的二分事件用 Jensen 压低到两点律，再用两点 KL 关于第一参数的二阶导数至少为四。全路径的 TV 至多此数加两停下律的提前停止概率之和，后者至多 \(2\mathbb P(\mathcal C>\zeta\mid D_0)+\sqrt{\zeta/2}\)。先取小固定 \(\zeta\) 即得。MX29 只收常数，保住了起点上一切半移偶的信息，独立起点的 \(\log h\) 下端在这里没有证明。

### 5.4　原 Wilson 作用上一个可核范围

作全边的预定每遍扫描，复制前至少留 \(n\) 整遍作真实最大耦合。若
\[
             q_\beta=18\sqrt{1-e^{-\beta^2/4}}<1 ,
\]
则 \(\mathbb P\{\mathcal C>0\}\le |\mathcal E_{\rm 全}|q_\beta^n\)，对独立或半移起点均可用。改变一根共面邻边使合力变化至多 \(2\beta\)。MX24 的 \(1/4\) 曲率给两单边律亲和度至少 \(e^{-\beta^2/8}\)，TV 至多 \(\sqrt{1-e^{-\beta^2/4}}\)。沿邻边逐个替换，每根最多十八个邻居。最大耦合下，每扫完一遍最大失配概率上端乘 \(q_\beta\)，遍内已更新的邻居只改善这个上端。用全格并界，若两份已完全相同则后面可一直相同。固定余量 \(q_\beta<1\) 时预热 \(O(\log\ell)\) 遍足以压倒每个固定物理前缀的四体积。此范围和 [QH21](../physical-cut132/README.md) 一样只在小 \(\beta\)。当前连续历史 \(\beta\to\infty\)，逐边最坏 TV 界在该处不能使用这个归纳。

### 5.5　把复制缩到闭合回路，允许点规和中心共同对齐

选择合适的次序，MX1 还可只在两张片的**闭合回路**上计费。对每次最后更新，以下规则沿同一固定表实施。两片各有 \(n_{\rm sp}\) 个顶点时，原来每片 \(3n_{\rm sp}\) 根边，让生成树的边先配齐就有 \(n_{\rm sp}-1\) 次免费。

给定已配齐的终点边图 \(D\)，它由已经完成最后一次更新的标记边组成。两份当前场在 \(D\) 上逐边相等，公共值记 \(u\)。先只取点规群，或扩大为点规群和空间三位平坦中心的积。记
\[
 \mathcal H_D(u)=\{h:(h u)_e=u_e,\ \ e\in D\},
 \qquad R_h x=z_e h_v x h_w^{-1}\quad(e=(v,w)).
\]
\(z_e=\pm1\) 取选定平坦代表。不用中心时恒为一。每个 \(h\) 作用于**整场**，在当前边上 \(R_h\) 是四维正交作用。取该紧子群的概率 Haar。它只由已配边上的平行移动和环路决定。用每个连通分量的一棵树传播根处的点规值，余下每条边给一个环路共轭等式。无中心时根处的可选群为所有这些环路的共同中心化子。单位四元数的共轭只转动虚部，故依次可能为整群、绕一根轴的圆群或 \(\{\pm1\}\)，取决于所有虚部分别为零、张成一维或至少二维。给定一份中心号，还需同时把各虚部送到带相应符号的虚部，实部也要相符。有解时整份解为前述群的一个陪集。各允许的中心号等权。用第一、第二个线性无关虚部选正交架，退化时按固定基向量补齐，即有可测选择。未入图的点规值仍可任取 Haar。以下积分不必对四维全场重新求配分量。

令 \(k_F(x)=\exp(F\cdot x-\Phi(F))\)，用更新前的两个当前合力计算
\[
  p_F(x)=\int_{\mathcal H_D}k_F(R_h^{-1}x)\,dh,\qquad
  p_{G'}(x)=\int_{\mathcal H_D}k_{G'}(R_h^{-1}x)\,dh .
\]
非标记步不变。标记步的实验律下先按 \(k_F(x)dx\) 抽第一新边，再按
\[
           \frac{k_{G'}(R_h^{-1}x)}{p_{G'}(x)}\,dh
\]
抽 \(h\)。第二链先填 \(y=R_h^{-1}x\)，再把该链整份场用 \(h\) 变换。两份此时在 \(D\cup\{e\}\) 上相等。比较律唯一的改动是给第一抽的密度乘 \(p_{G'}(x)/p_F(x)\)。这是概率密度，因为乘子沿轨道不变，\(k_F\) 在轨道上平均为 \(p_F\)。把比较律的联合密度换元为 \(x=R_h y\)，得到
\[
            k_{G'}(y)\,\frac{k_F(R_h y)}{p_F(y)}\,dy\,dh .
\]
对 \(h\) 积完，第二链在整场变换前的新边条件律恰为自身真实核。整场变换保持作用，且任一指定单边的真实重抽都与该群交换。因此给第一起点和表后，比较律下第二终点的**群不变观测**仍服从独立平衡分布。严谨地，从终点把不变测试逐步向前作条件平均，每一步得到原重抽算子作用后的同一不变函数，最后再对独立起点积分。没有要求依历史选出的点规变换保持未取商的场分布。

只用点规时沿用 MX26。若还用中心，终点测试改成
\[
       \max_{z\in(\mathbb Z/2)^3}
                  \langle V(\omega_0),F(z\omega'_{\rm 终})\rangle>\delta_0 .
\]
它对第二份场不变，实验律下包含原事件，比较律上端至多乘八。起点的小概率不变。故 MX1、MX27–28 可把 \(\mathcal L,\mathcal C_\xi\) 换成
\[
 \begin{aligned}
 \mathcal L_{\rm 环}
   &=\sum_{\rm 标记}\log\big(p_F(x)/p_{G'}(x)\big),\\
 \mathcal C_{\xi,\rm 环}
   &=\sum_{\rm 标记}\frac1{\xi(1+\xi)}
              \log\int p_F(x)^{1+\xi}p_{G'}(x)^{-\xi}\,dx .
 \end{aligned}                                                     \tag{MX29a}
\]
MX25 用同一轨道平均逐步积分。对 \(p_F/p_{G'}\) 的 \(1+\xi\) 次幂按分母作 Jensen，可知每一项至多为 MX24 中将 \(G'\) 换成任一 \(R_hG'\) 后的对应项。记
\[
 d_D=\min_{h\in\mathcal H_D}|F-R_hG'|,\qquad
 \mathcal C_{\rm 环}
   =\frac12\sum_{\rm 标记}d_D^2
            \min\{1/4,\ 1/(|F|-d_D)_+\} .                         \tag{MX29b}
\]
零分母按无穷取。延长段上范数至少为 \((|F|-d_D)_+\)，故 \(\mathcal C_{\xi,\rm 环}\le\mathcal C_{\rm 环}\)。在 \(|F|\ge b\beta,\ d_D\le b\beta/2\) 的步上代价至多 \(d_D^2/(b\beta)\)。其它步仍用原上端。这里没有要求六钉合力逐点远离零。

若新边连接图中的不同分量，且**至少一侧是树分量**，孤点亦计为树，可只按两条真实核作任意耦合，再选一个 \(h\) 将第二新值送到第一新值。此时在该侧端点可取任意点规值，作用在当前边上传递，\(p_F=p_{G'}=1\)，MX29a 的两项恒为零。MX29b 在合力长度不同时未必给零，该步可直接删掉。当两侧都已有非平凡环路时，根处可能受约束，不能保证合并免费。为确保上述计数，最后一次更新的次序在每片取一棵生成树的所有边在先，然后再配其余边。可在 MX21 的往返表中把非树边列于正向扫描最前面，树边列于其后。于是每片只需支付 \(2n_{\rm sp}+1\) 根边。若不对次序作约定，逐步用实际的 \(\mathcal H_D\) 判断。

## 6　全部动量的正能量窗，以及全零行的单独试验

此节改用四段弧。保留 MX2 和同一 Wilson 历史。取固定开窗 \(I\Subset(0,\infty)\)，在其内部的闭区间有至少 \(c k_0\) 份能量。用下表区分两种试验。表中 \(P\) 始终是热空间投影。

| 读数 | \(P\) | \(k_0\) | 所需物理输入 |
|---|---|---|---|
| 普通圆内的全部动量 | \(I_{\rm op}\) | \(\kappa\) | VI4 或任一同阶计数下端 |
| 有限平移群不变行 | \(P_\Gamma=|\Gamma|^{-1}\sum_{z\in\Gamma}U_z\) | \(L\) | T2 内，\(I\) 含有 \(\nu\) 正质量的内窗，T4、T30、T32 |

第二行只在移动盒。纵向平移阶除以 \(L\) 趋于无穷，两个旁观阶都趋于无穷，可取各阶为所需整数上方的偶数。按每个有限前缀在原格对齐该群。用 [DL30](../physical-dilation134/README.md) 或 [T32](../physical-torus135/README.md) 的同一有限群说明，将投影后的每个固定正时长热和与真全零行比较，绝对差 \(o(L)\)。有限格的角色仍为同余角色。**第二行另用正的平移闭合**，§7 另在无缝圆上保留全零行的下端。

### 6.1　正核和带符号的滤波

固定 \(r>0\)，取 [VI22–23](../physical-visible135/README.md) 的
\[
 X_*=(K_r/K_{2r})T_r=\alpha T_r,\qquad
 F_*(x)=x^j(1-x)^k/C,\quad C=(j/(j+k))^j(k/(j+k))^k,
\]
\[
 D=P F_*(X_*)^{2n},\qquad
 B=P [X_*^j(1+X_*)^k/C]^{2n}
                  =P\sum_l b_l X_*^l,\qquad b_l>0
\]
（求和只取非零系数）。\(j,k\) 为正整数。选 \(n\) 足够大，\(nj,nk\ge3\)。给定任意小 \(\xi>0\)，可以使
\[
 \begin{gathered}
 |D(x,y)|\le B(x,y),\qquad \|B\|_{\rm op}\le C_n,\quad
 \operatorname{Tr}B^4\asymp_n h,\qquad
 \operatorname{Tr}D,\ \operatorname{Tr}D^2,\ \operatorname{Tr}D^4
                         \asymp_n k_0,\\
         \operatorname{Tr}(\mathbf1_{I^c}(E) D^4)
                      \le\xi\operatorname{Tr}D^4 .
 \end{gathered}                                                    \tag{MX30}
\]
这里 \(D\succeq0\) 但逐点可变号。选择 \(j,k\) 使 \(|F_*|\) 在给定内闭区间的像上的最小值大于外窗的最大值。具体地，在两像端先使 \(t\log x+(1-t)\log(1-x)\) 等高，之后将 \(t\) 近似为 \(j/(j+k)\)。两端之间有唯一峰，窗外有严格下降。因 \(\alpha=1+O(\epsilon)\)，靠近一而略超过一的实根也满足外窗上端。

核对上端所用的和。令 \(x_i=\alpha e^{-rE_i}\)，对本文所需固定整数 \(b\ge1\) 有
\[
        \sum_{i\in P}x_i^b(1-x_i)^4\lesssim_b k_0 .               \tag{MX31}
\]
第一行把四次展开为五个正时间迹的组合。\(x_i=(Z_r/Z_{2r})e^{-r(E_i-a)}\)，\(Z_r/Z_{2r}=1+O(\kappa/h)\)，共同 \(h\) 项相消到 \(O(h(\kappa/h)^4)\)。第二行先用 T30 的四阶和。因为 \(v_i=E_i-a\ge-o(1)\)，有 \(|1-e^{-rv_i}|\le C_r|1-e^{-v_i}|\)。改归一所添的 \(O(h(\kappa/h)^4)=O(L^8/h^3)=o(L)\)，沿 [T2](../physical-torus135/README.md) 成立。每块真实重数全保留。由 MX31 固定付一份 \(x^j(1-x)^4\) 后，其余幂在外窗有严格倍率损失，取大固定 \(n\) 即得 MX30。\(P=P_\Gamma\) 或恒等均逐点保正，故滤波时逐个系数取模给 \(B\) 的逐点支配。

### 6.2　在同一批四片上保留两份相隔的证据

令 \(N=|D|_{\rm pt}\)，\(J=N^2\)，\(W=B^2\)，后两个平方作算子乘积。则 \(0\le J\le W\) 逐点。写
\[
 \sigma(x,y)=(J(x,y)/W(x,y))^2,\quad
 F=1_{\{\sigma(x_1,x_3)>\delta\}},\qquad
 F'=1_{\{\sigma(x_2,x_4)>\delta\}}.
\]
在密度 \(\prod_{i=1}^4 B(x_i,x_{i+1})/\operatorname{Tr}B^4\) 下，\(x_5=x_1\)。有固定小的 \(\delta>0\)，使
\[
     \Pr(F=F'=1)\gtrsim k_0/h,\qquad
                   \Pr(F=1),\Pr(F'=1)\lesssim k_0/h .            \tag{MX32}
\]
证明用被普通分子支配的**正**权 \(\prod_i N(x_i,x_{i+1})\)。其质量是
\[
    \operatorname{Tr}N^4\ge\operatorname{Tr}D^4,\qquad
    \operatorname{Tr}N^4\le\|B\|_{\rm op}^2\operatorname{Tr}D^2 .
\]
前式先在四片上逐点取模，后式用 \(\|N\|_{\rm op}\le\|B\|_{\rm op}\)。对径两片的边缘恰是 \(J(x,y)^2\)。在 \(\sigma\le\delta\) 处，其积分至多
\[
       \sqrt\delta\iint JW
       =\sqrt\delta\operatorname{Tr}(N^2 B^2)
       \le\sqrt\delta\,\|B\|_{\rm op}^2\operatorname{Tr}D^2 .
\]
扣两次即有交的下端。普通两片的分子 \(W(x,y)^2\) 在 \(\sigma>\delta\) 上至多 \(J(x,y)^2/\delta\)。这也给上端。MX30 的谱定位只对**有号**的 \(\operatorname{Tr}D^4\) 成立，没有给单个 \(F=1\) 的样本指定能量。

**真实试验。** 按概率比例
\[
       \Big(\prod_i b_{l_i}\Big)
                 \operatorname{Tr}(P X_*^{l_1+\cdots+l_4})
\]
抽四个整数。第一行直接在一只周长 \(r\sum l_i\) 的普通圆上按 \(l_i r\) 布置四片。第二行给四个长度后，再按
\[
         \Pr(z\mid l_1,\ldots,l_4)\ \propto\
                       \operatorname{Tr}(U_z X_*^{\sum l_i})
                   \qquad (z\in\Gamma)
\]
选一次真实平移闭合。四边展开中的四份群平均可将前面三份依次搬到后一份，每份改动都只平移一张片，因 \(B,J\) 对任一端单独的 \(\Gamma\) 作用都不变，故 \(F,F'\) 不变。第四份累计平移正是 \(z\)。实际缝可放在两读片之间的空隙内。对准缝的 Wilson 面跨过格点识别后仍有原六条旁路。闭合和长度在以下更新中始终固定。每份试验都在自己的真格上，两链用相同几何。

### 6.3　全步驻留仍可附在第一份证据上

以 \(g=g_{3r}\) 为基准，取 \(D_0=X_*^{-1}D\)，负次幂只表示在多项式中约掉一个 \(x\)。写 \(U_0^2(x)=D_0(x,x)\)，\(U_1^2(x)=D(x,x)\)。由 MX31，
\[
        \|U_0\|_2^2+\|U_1\|_2^2\lesssim k_0,\qquad
                         \langle g,U_0\rangle\lesssim\sqrt{\epsilon k_0}.
\]
后式将 \(D_0^{1/2}=X_*(1-X_*)Q\)，其余谱因子 \(Q\) 允许带号。因 \(2nj-3\ge1,\ 2nk-2\ge4\)，\(\|Q\|_{\rm HS}^2\lesssim k_0\)。按行二范的积分三角不等式，只需控制
\(\||X_*(1-X_*)|_{\rm pt}g\|\lesssim\sqrt\epsilon\)，由 [UW2](../physical-surgery134/WINDOW.md) 用 \(r,2r\) 及 \(\alpha=1+O(\epsilon)\) 即得。

对 \(0\le t\le r/2\)，有 \(T_t U_0\ge\alpha^{-1/2}U_1\)，由逐点正性和 \(e^{-2tE_i}\ge e^{-r E_i}\) 得出。按 §2.1–2.2 取最长圆的步数代 \(\ell\)，\(r/2\) 的步数代 \(m_0\)，\(\sqrt\alpha\,U_0/\sqrt{k_0}\) 代 \(u\)。所有用到的固定长度有 MX2，对其间的时长用迹单调性。得到一张对全部长度共用的 \(H\) 满足
\[
 \mu_{3r}(H)\lesssim\epsilon^{1-\gamma},\qquad
 \langle U_1,(T^j-T_{H,j})U_1\rangle\lesssim k_0\epsilon^\gamma
\]
对不超过最长圆的全部 \(j\) 成立。\(U_1\) 满足 MX13 的测试条件，因为 \(U_1\le\sqrt\alpha U_0\)。这张单片集对 \(\Gamma\) 不变。在每种几何上，普通单片质量上端仍为 \(O(\epsilon^{1-\gamma})\)。平移闭合的对角 \(T_t(x,zx)\le T_t(x,x)\le T_{3r}(x,x)\)，而相应迹 \(\sim h\) 由下一小节的非平凡热和上端。

令 \(B_H=P\sum_l b_l\alpha^l T_{H,lr/\Delta}\)，\(W_H=B_H^2\)。在 MX32 的真实混合律下，保留 \(\mathcal A_H\) 后，对各端独立平移不变的读数，对径子密度分子可用 \([W_H(x,y)]^2\)，用的是 \(P\) 与受限核对易且 \(P^2=P\)。又
\[
 J(x,y)\le\|D(x,\cdot)\|\|D(y,\cdot)\|
                 \le\|D\|_{\rm op}U_1(x)U_1(y).
\]
因此
\[
 \operatorname{Tr}B^4\,\Pr(F=1,\mathcal A_H^c)
    \le 2\delta^{-1/2}\iint J(W-W_H)
                  \lesssim k_0\epsilon^\gamma .                   \tag{MX33}
\]
末步把 \(W-W_H\) 展开为两段长度和。群平均在与 \(U_1\) 配对时可直接删去，因单片对角不变。\(F'\) 相同。这一步不要求不同普通圆的未筛路径能放在同一概率空间上。

### 6.4　回到同一几何的真实更新

记 \(p_0=k_0/h\)。对每份几何固定两个小段，分别以第一、第三片为中心，半宽 \(b\) 取一个固定正物理区间，最大值严格小于所有段长的四分之一。令 \(R_j\) 为给两段外原场的 \(F\) 条件期望。它只读四张端片。依 §3 对半宽作同一平均，得到 \(Z,Y\)。两外侧资料保留 \(F'\)，故
\[
 \langle Z,F'\rangle=\langle F,F'\rangle\gtrsim p_0,\qquad
 \langle F,Z\rangle=N_0^{-1}\sum_i\|R_{j_i}\|^2
                                  \ge\|Z\|^2\gtrsim p_0 .
\]
下端和内积都按混合律计算。最后一步用 \(\|F'\|^2\lesssim p_0\)。每份几何内 MX15 的独立性和平方差仍成立，初始上端这次只需 \(\|R_j\|^2\le\|F\|^2\)。因此 MX20–23 取 \(p_0\) 成立，\(N_0\) 和 \(r/(w\Delta)\) 同阶。连续钟、往返或短表均适用。相应低谱投影在每份几何各自取，不能把不同几何的维数相加当成同一生成元的秩。

为在比较律下保留同一份几何，需要控制每个长度和每个平移的 \(\Pr(F=1\mid\text{几何})\)。第一行长度组合有限且混合权有固定正下端，故逐份至多 \(C\kappa/h\)。第二行亦有
\[
  \sup_{\rm 几何}\Pr(F=1\mid\text{几何})\lesssim\kappa/h,\qquad
                     E\Pr(F=1\mid\text{几何})\asymp k_0/h .      \tag{MX34}
\]
确实，固定四个长度后，给平移 \(z\) 的对径分子为
\(A_1(x,y) A_2(x,zy)\)，\(A_i=X_*^{l_{2i-1}+l_{2i}}\)，反向平移可改记 \(z^{-1}\)。各 \(A_i\) 分作 \(P A_i+ (1-P)A_i\)。与 \(F\) 积分时交叉项为零，因为 \(F\) 对各端独立平移不变。双 \(P\) 项由 MX32 和长度混合权的下端至多 \(C k_0\)。另项由 Cauchy 和 [DL7](../physical-dilation134/README.md) 的全部非平凡标记热和，至多
\(\|(1-P)A_1\|_{\rm HS}\|(1-P)A_2\|_{\rm HS}\lesssim L^2\)。同理各平移闭合迹都是 \(h+O(L^2)\)（用 \(X_*\) 归一），从而分母一致 \(\asymp h\)。这里不对每个平移声称 \(O(L/h)\) 的小概率。

最后仍只对第一、第三两张片使用 MX24。比较律下给定几何的第二终点独立，故用 MX34 代 MX7 得
\[
 \mathbb Q(\mathcal D)\lesssim p_0\kappa/h,\qquad
 \boxed{\quad
  \mathbb P\{\mathcal L\ge(1-\eta)\log(h/\kappa)\}
                 \gtrsim_\eta k_0/h .\quad}                      \tag{MX35}
\]
可同样改用 \(\mathcal C_\xi\) 或 \(\mathcal C\)。真实终点还可要求 MX33 的全步驻留。使用预定每份几何的一次往返时，混合试验的下端也要求其中至少一种真实几何有同样的下端。每个固定前缀的几何表有限，可在同表逐一核查。若不另允许平移闭合，本节只取第一行，另可用 §7。全零行的 \(L/h\) 在第二行是**平均下端**，没有给每个平移相同的下端。

## 7　不改闭合，用普通圆读出全零行的一项必要条件

本节只用 \((L,Y,Z)\) 的普通圆，取 T2 和 §6 表第二行。下文 \(P=P_\Gamma,\ k_0=L,\ \kappa=L^2\)，\(\Gamma\) 含第一轴半移。\(P\) 只用来校准一个**读数**，可对普通两片表的自变量直接作平移平均。采样和更新都不用平移缝。代价是单个读数的上端和两次读数同时成立的下端相差一个 \(L\)，由此缩短可证的热浴时间。

用 §6 的多项式和核
\[
 A=\sum_l b_l X_*^l,\quad B=P A,\quad
 N=|D|_{\rm pt},\quad f(x,y)=1_{\{N(x,y)>\tau B(x,y)\}} .
\]
\(\tau>0\) 为小的固定数。\(f\) 实对称且对两端**各自**的 \(\Gamma\) 不变。用 §6.2 第一行的物理长度抽签，四片的真实密度正比于 \(\prod_i A(x_i,x_{i+1})\)。其中 \(x_5=x_1\)。换成两组相对的**弧**读
\[
        F=f(x_1,x_2),\quad F'=f(x_3,x_4),\qquad
        \mu_f=E F=E F',\quad q_f=E FF'.
\]
读数只需各弧的两个端片。下面的时间按 \(\ell_* = r/\Delta\) 计，所有圈长步数与其同阶。

### 7.1　保留全零行，投影外的贡献不抵消

有
\[
 \boxed{\qquad
           c L/h\le q_f\le\mu_f\le C L^2/h .
 \qquad}                                                         \tag{MX36}
\]
写 \(J_f(x,y)=f(x,y)A(x,y)\)。逐端群不变给 \(P J_f=J_f P=P J_f P=f B\)，末项为逐点乘法。真实反射的平方范数给
\[
 \begin{aligned}
 \operatorname{Tr}A^4\,q_f
 &=\operatorname{Tr}(J_f A J_f A)=\|A^{1/2}J_f A^{1/2}\|_{\rm HS}^2\\
 &\ge\|B^{1/2}(f B)B^{1/2}\|_{\rm HS}^2
 \ge\int f_{12} f_{34}\prod_{i=1}^4 N(x_i,x_{i+1})\,d^4x .
 \end{aligned}
\]
第一次不等式只取该算子的 \(P\) 块。第二次用 \(B\ge N\) 逐点。扣除 \(f_{12}=0\) 的无号质量至多
\[
       \tau\operatorname{Tr}(B N^3)
          \le \tau\|B\|_{\rm op}\|N\|_{\rm op}\operatorname{Tr}D^2 .
\]
另一处相同。由 MX30 和 \(\int\prod N\ge\operatorname{Tr}D^4\)，取固定小的 \(\tau\) 得下端。这里 \(\operatorname{Tr}A^4\asymp h\)，并未用 \(D\) 的每个矩阵元非负。只有将读数放在两条相对的弧上，以上平方范数的证明才直接适用。

为证上端，令 \(c_B=(\sum_l b_l)^2\)。用 MX31 证明第一行时的三只普通迹，得到 \(\sum_i x_i^2(1-x_i)^2\lesssim\kappa\)。因 \(B^3-c_B B\) 的多项式在 \(0,1\) 均为零，
\[
 \|B^3-c_B B\|_{\rm HS}\lesssim\sqrt\kappa,\quad
 \|(1-P)A\|_{\rm HS}+\|(1-P)A^3\|_{\rm HS}\lesssim\sqrt\kappa .
\]
第二式用 DL7。把 \(\iint f A\,A^3\) 按 \(P,1-P\) 展开，两混项为零。双 \(P\) 项用 \(f B\le N/\tau\) 及上式，至多 \(C(k_0+\sqrt{k_0\kappa})\)。另项由 Cauchy 至多 \(C\kappa\)。得 MX36。每份固定长度的普通圆有固定正混合权，故两读数在各自几何中的概率也都至多 \(C\mu_f\)。

### 7.2　真实终点仍集中在整圆的稀有集

存在共用单片 \(H\)，在这批普通圆上
\[
 \mu_{\rm 单片}(H)\lesssim\sqrt\epsilon,\qquad
 \Pr(F=1,\mathcal A_H^c)+\Pr(F'=1,\mathcal A_H^c)
                     \lesssim\kappa\epsilon^{1/4}/h=o(L/h) .      \tag{MX37}
\]
沿 T2，由 [S133.4](../physical-spectral133/README.md)、[DL1 的压强比较](../physical-dilation134/README.md) 有 \(\epsilon\lesssim L\sqrt{\epsilon_n}+L^2/h\)，\(h\gtrsim\epsilon_n^{-1}\)，\(\epsilon_n=c_n+1/X_n\)。故 \(L\epsilon^{1/4}\to0\)。

证明还要把 **\(1-P\)** 的路径漏量纳入。写 \(D'_t=(1-P)T_t\)，\(\operatorname{Tr}D'_t\asymp\kappa\)，下端用 \(\Gamma\) 中的半移。对 \(g=g_{3r}\)，任意所用固定 \(0<v<3r\)，有
\[
              \||D'_v|_{\rm pt}g\|\lesssim\sqrt\epsilon .
\]
理由是 \(D'_v\) 为 \(T_v-U_z T_v\) 的平均。对每个 \(z\)，两核均非负且有同一上端 \(K_v g_v(x)g_v(y)\)，其逐点最小值和 \(g_v\) 的配对至少为 \(\operatorname{Tr}(U_z T_{2v})/K_v=1-O(\epsilon)\)，这里用 DL7 一致控制非平凡热和。两核平均是收缩，等于最小值加一半的绝对差。按 VI5 即得。\(D'_t\) 是正半定算子。用其行二范依 §2.1–2.2 对 \(A,A^3\) 的所有时长 \(t\) 取同一 \(H\)，并上 §6.3 的名单，都取 \(\gamma=1/2\)。于是
\[
 0\le\operatorname{Tr}\big[D'_t(T_t-T_{H,t/\Delta})\big]
               \lesssim\kappa\sqrt\epsilon .                       \tag{MX38}
\]
上端把 \(D'_t(x,y)\) 取模，逐点用
\(\sqrt{D'_t(x,x)D'_t(y,y)}\) 支配，再用 MX13。下端及下一步可同时验证。取 \(C'_t=(1-P)T_{H,t/\Delta}\)，则 \(\operatorname{Tr}[(C'_t)^2]\le\operatorname{Tr}[(D'_t)^2]\)。事实上在 \((1-P)\) 空间中 \(1_HT1_H\) 的正本征根按序不超过一步 \(T\) 的本征根，因 \(H\) 群不变，故升至 \(2t/\Delta\) 次后求和即得。Cauchy 给 MX38 的下端，展开平方又有
\[
 \|D'_t-C'_t\|_{\rm HS}^2
           \le2\operatorname{Tr}\big[D'_t(T_t-T_{H,t/\Delta})\big] .
\]
故在 \(\iint f A\,A^3\) 中换到逐段全步保留核 \(A_H,A_H^3\)，双 \(1-P\) 项的变化至多 \(C\kappa\epsilon^{1/4}\)，混项仍为零。这里 \(A_H=\sum_l b_l\alpha^l T_{H,lr/\Delta}\)。

双 \(P\) 项由 \(B_H=P A_H\) 给出。用 MX33 前的首达界及 \(f B\le N/\tau\le U_1(x)U_1(y)/\tau\) 得
\[
 \iint fB(B-B_H)+\iint fB(B^3-B_H^3)\lesssim k_0\sqrt\epsilon .
\]
于是 \(\|f(B-B_H)\|_{\rm HS}^2\lesssim k_0\sqrt\epsilon\)。把另一因子 \(B^3\) 写成 \(c_B B\) 加 §7.1 的余项，双 \(P\) 项的损失至多
\(C(k_0\sqrt\epsilon+\sqrt{k_0\kappa}\epsilon^{1/4})\)。两部分相加、除以 \(\operatorname{Tr}A^4\) 即得 MX37。

### 7.3　普通圆的最后更新反查

取两条链**独立平衡起点，同一长度组合**，固定表按 §5 只标记第三、第四片的最后更新，每个被标记的边至少更新一次。所有边各自的总更新次数至多
\[
                   \alpha_*\,\ell_*^2(q_f/\mu_f)^2 .             \tag{MX39}
\]
这里 \(\alpha_*>0\) 固定足够小。原限在每个有限前缀先取，任意一遍或固定遍数均可，沿 T2 还可保证 \(c\ell_*^2/L^2\) 遍。无需倒序。于是
\[
 \boxed{\begin{aligned}
 \mathbb P\{\mathcal L\ge \log(q_f/\mu_f^2)-C\}&\gtrsim q_f,\\
 \mathbb P\!\left\{(1+\xi)\mathcal C_\xi\ge
    \log(q_f/\mu_f^2)-\xi^{-1}\log(\mu_f/q_f)-C_\xi\right\}
                                                        &\gtrsim q_f .
 \end{aligned}}                                                  \tag{MX40}
\]
\(0<\xi\le1\) 固定，\(C_\xi\) 是常数。两事件的下端还可要求第一条链的真实终点有 \(F'=1,\mathcal A_H\)。也可用 \(\mathcal C\) 或 §5.5 的环路版本。特别地，第一行门槛可取 \(\log(h/L^3)-C'\)。第二行取 \(\xi=1/100\)，用 \(\log L\le(\log h+O(1))/10000\)，可取 \(\mathcal C_\xi\ge0.97\log h\)，概率 \(\gtrsim L/h\)。

证明在第一、第二片各取一段小的固定物理半宽区间，使两段和第三、第四片分开。用 §6.4 的 \(R_j,Z,Y\) 处理 \(F\)。有
\[
 0\le Y\le1,\quad EY=\mu_f,\quad
 \langle Z,F'\rangle=q_f,\quad
 \|Y-Z\|^2+\mathscr E(Y)\lesssim\mu_f/\ell_*^2 .
\]
故在每物理前缀原格足够细时 \(\langle Y,F'\rangle\ge 3q_f/4\)。照 MX22，应用 MX39 后配对下降至多 \(C\sqrt{\alpha_*}\,q_f\)。因 \(0\le Y\le1\)，MX37 允许再要求第一条链的终点整圆驻留。令 \(W\) 为 \(Y(\omega_0)F'(\omega'_{\rm 终})\) 乘这项附加要求。复制保证 \(E_{\mathbb P}W\gtrsim q_f\)，独立性和逐份长度上端给 \(E_{\mathbb Q}W\lesssim\mu_f^2\)。因此
\[
 E_{\mathbb P}[W1_{\mathcal L<a_1}]\lesssim e^{a_1}\mu_f^2,\qquad
 E_{\mathbb P}[W1_{\mathcal L>(1+\xi)\mathcal C_\xi+a_2}]
                                      \le e^{-\xi a_2}\mu_f .
\]
第二式用 \(W\le Y(\omega_0)\) 和 MX25。第一式取 \(a_1=\log(q_f/\mu_f^2)-C\)，第二式取 \(a_2=\xi^{-1}\log(\mu_f/q_f)+C'_\xi\)，即得 MX40。若用 §5.5，本节两读数对各片同时的中心作用不变。

这里的全零行在**下端证明中**被完整保留。实际 \(F=1\) 的样本可以还带非零标记，未把样本指认为独立的全零热标签。MX40 中的 \(\mathcal L,\mathcal C\) 都只需记录同一普通圆上的两份场和最后更新。若只想做尾部否证而不计算 \(q_f,\mu_f\)，可对任意一遍扫描直接取 \(0.97\log h\) 和 \(L/h\) 这两个尺度。

### 7.4　再把四弧试验放进同一只普通圆

可以连周长的抽签也去掉。选 \(r\) 足够小使 \(e^{-r\sup I}>1/2\)，则 §6.1 的峰位可取 \(j>k\)。取 \(n\ge3\)，记
\[
  l_0=2nj,\quad l_1=2n(j+k)<2l_0,\quad
  c_l=2l_0-l,\qquad R=4l_0 r,\qquad A_l=X_*^l .
\]
每次在**同一周长 \(R\)** 的普通圆上，均匀选 \(l_0\le l\le l_1\) 的一个整数，四片置于 \(0,lr,R/2,R/2+lr\)。两条链用相同的整数。所有时间间隔都至少 \(6r\)。仍用 §7 的 \(f\)，只在片位上作有限次选择，按这项平均定义 \(\mu_f,q_f\)。则 MX36–40 全部成立。测尾部时可逐一试这批相对片位，至少一份有同阶下端。

事实上令 \(J_l=f A_l\) 为逐点积。由于 \(A=\sum b_i A_i\)，\(c_l\le l_0\)，并且 \(\|X_*\|_{\rm op}=\alpha=1+o(1)\)，谱序给出 \(A\preceq C A_{c_l}\)。例如可取 \(C=\sum_i b_i\alpha^{i-(2l_0-l_1)}\)，用 \(\alpha\ge1\) 及最短连接弧。于是
\[
 \begin{split}
 \sqrt{c k_0}
 &\le\|A^{1/2}J_f A^{1/2}\|_{\rm HS}
     \le\sum_l b_l\|A^{1/2}J_l A^{1/2}\|_{\rm HS}\\
 &\le C\sum_l b_l\|A_{c_l}^{1/2}J_l A_{c_l}^{1/2}\|_{\rm HS},\\
 \|A_{c_l}^{1/2}J_l A_{c_l}^{1/2}\|_{\rm HS}^2
 &=\operatorname{Tr}X_*^{4l_0}\,\Pr_R(F=F'=1\mid l).
 \end{split}                                                      \tag{MX41}
\]
首式用 MX36 的未归一下端。谱序一步可在共同热基中逐个矩阵元取模平方，左右各付一个因子 \(C\)。整数表有限，末行分母 \(\asymp h\)，所以平均交下端成立。这一步无需点态比较不同时间的热核。

单项边缘分子为 \(\iint f A_l A_{4l_0-l}\)，两个核在同一对端点上取值。双 \(P\) 项用
\[
 f P A_l\le N/(\tau b_l),\qquad
             \|P(A_{4l_0-l}-A_l)\|_{\rm HS}\lesssim\sqrt\kappa ,
\]
其余按 MX36。漏量上端同样逐项成立。具体地 \(P A_l\) 与 \(P A_{4l_0-l}\) 各自减去全步保留核后，和 \(f P A_l\) 的配对至多 \(C k_0\sqrt\epsilon\)，由 §6.3 的首达估计。再按 MX37 展开，非平凡项用 MX38，即得原上端。建立名单时将上述固定时长全部计入。给 \(l\) 的各读数概率至多为平均值乘整数总数，故 §7.3 的两路径比较原样适用。只在一只圆上做校准也够，因为该圆对径联合律逐点开根得到 \(T_{R/2}/\sqrt{K_R}\)，取算子范数后再按正谱开整数次根得到 \(T_r\)，从而可组成 \(X_*,A_l,P A_l\)。用途是给精确律定义读数，没有给出有限样本的稳定逆谱算法。

同一证明还允许 \(P=I_{\rm op},\ k_0=\kappa\)。此时没有 \(1-P\) 项，§6.3 直接给 MX37 的 \(o(\kappa/h)\) 漏量，对固定空间或 DL1 移动盒均适用，无需 T2。现在 \(\mu_f\asymp q_f\asymp\kappa/h\)，按 §6.4 有 \(\langle F,Y\rangle\gtrsim\kappa/h\)，因此连续钟或固定往返仍能取任意固定扩散时间，最后只复制第一、第二片。这样在一只普通圆上即可给全部动量的正能量窗做 MX35 的测试。采用 \(P=P_\Gamma\) 的全零行时仍只保证 MX39 的时长。


### 7.5　原边分组往返可把 \(L^2\) 的时间损失减为对数

对 §7.4 的单只普通圆，仍用逐边原 Wilson 条件核。只限制扫描顺序，不改变任何单边的核。令所有周期为偶数。按边方向和起点四坐标之和的奇偶分成八组。同一组内两边不会出现在同一基本面，因此各边重抽交换，乘积恰为一次该组的条件投影。允许再把各组拆成固定有界份。比如先按两片的非树边、树边、其它边拆分，用往返的末次倒序确保先配齐两棵树。

固定 \(l\) 和一遍的组序，组数为 \(c_*\)，依次扫一遍再倒序一遍。记一次往返算子为 \(\mathcal P=W^*W\)，谱在 \([0,1]\)。组内的实际逐边次序可任选。两读数支持的最小起点时间距离为 \(c_l r/\Delta\)。令
\[
        M=\left\lfloor\frac{(2l_0-l_1)\ell_*-1}{2c_*}\right\rfloor ,
\]
若不同整数使用不同组数，分母取最大者。则对任意 \(0\le k\le M\)，有
\[
       \langle F,\mathcal P^k F'\rangle=\langle F,F'\rangle .
\]
这个等式逐个 \(l\) 成立。每次整组重抽在作用于一个函数时，只需更新所读的该组边。它们的条件核只需同基本面的其它边，时间支撑至多各向扩一层。只要此次要更新的这些边与 \(F\) 不交，条件平均保持和 \(F\) 的内积。顺次移动 \(2c_* k\) 次即得，见 [B3](../../2026-12-14/physical-bath109/CHAIN.md) 的分隔论证。这里用的是边的分组投影。

对 \(n\ge1,\ x\in[0,1]\)，取 \(2x-1=\cos\theta\)。若 \(J\) 是 \(2n\) 次公平抛币的正面数，则
\[
                  x^n=E\cos((J-n)\theta) .
\]
每项是 \(2x-1\) 的 Chebyshev 多项式，次数 \(|J-n|\)。在 \(|J-n|\le M\) 时，其矩阵元与 \(x=1\) 处相同。余项的算子范数至多一。用
\(E e^{s(J-n)}=\cosh(s/2)^{2n}\le e^{ns^2/4}\) 估计两尾。对整数 \(l\) 平均后得
\[
 \left|\langle F,\mathcal P^n F'\rangle-q_f\right|
                        \le 4\mu_f e^{-M^2/n} .
\]
因此 MX40 仍适用于
\[
 \boxed{\qquad
           1\le n\le M^2/\log(8\mu_f/q_f)
       \quad\text{次同一组序的往返} .\qquad}                       \tag{MX41a}
\]
沿 T2 至少允许 \(c\ell^2/\log(2+L)\) 次。证明只需将 §7.3 的起点 \(Y\) 换成 \(F\)，配对仍至少为 \(q_f/2\)，概率及起点条件化上端完全相同。MX37 此时还可对第一链的起点和终点**同时**要求整圆驻留。没有把每组全体边共享的顺序换作各边独立的连续时钟。

## 8　一份场的四分之一平移，固定对径片的短时反查

这一节不用两份独立样本。取空间第一轴可四分，\(\mathsf V\) 为该轴的真四分之一平移，故 \(\mathsf V^2=U\)。从**同一份**平衡场 \(\omega,\mathsf V\omega\) 开始。这样初始所有平移不变数据都相同。使用 §5 的最后两张对径片实验，包括 §5.5 同时允许点规和中心的版本。给下列三种表中的任一种，定义 \(\lambda\) 如下。

* 任何预定次序，各原边至多 \(r_*\ge1\) 次，标记两片每根空间边至少一次，令 \(\lambda=\sqrt{r_*}/\ell\)。
* 连续钟时长 \(t\)，令 \(\lambda=\sqrt{1+t}/\ell\)，另要求标记完成率趋一，例如 \(t\ge5\log\ell\)。这里按每个固定物理前缀计空间体积。
* 冻结 \(\pm(2d-m_*)\) 两张空间片，\(1\le m_*\le d\)。标记两片仍各更新齐全，其余任意预定更新，未冻结处的次数**不设上限**，令 \(\lambda=m_*/\ell\)。标记步外还可做保这些墙的真实条件整块重抽，最后标记不能被后续整块改动。两条链各自保自己的墙。使用 §5.5 时允许将墙随整场一起变换，冻结的含义是在相应点规和中心作用下保留原值。

当 \(\lambda\le\lambda_0\) 为足够小的固定范围，在两种路径律和两种费用的各自记号下，有
\[
 \boxed{\qquad \mathbb P\{\mathcal L\ge\log(1/\lambda)-C_0\}
             \ \ge c\,\kappa/h .\qquad}                            \tag{MX42}
\]
\(\mathcal C_\xi\) 在左端可用门槛 \((\log(1/\lambda)-C_\xi)/(1+\xi)\)，\(\mathcal C\) 可用 \(\log(1/\lambda)-C\sqrt{\log(1/\lambda)}\)。环路版本用 MX29a–b。对每一项，常数可与层、格距及表的次序无关。还可同时要求第一条真实链在起点和终点都满足 MX10 的全步事件。

例如只在两张片上各扫一遍，或固定一格内侧的两张片后在其它地方预热任意久再扫这两片，门槛均为 \(\log\ell-C_0\)。若取每根边至多 \(\ell^2/h^2\) 次，可保留 \(\log h-C_0\)。该例在每物理前缀先加细，\(\ell/h\) 可任意大。若不希望把门槛送到裸尺度，可固定小 \(b>0\) 冻结内侧相距 \(bR\) 的两片，令 \(m_*=\lfloor b\ell\rfloor\)。门槛变成 \(\log(1/b)-C_0\)。这些不同的试验只在各自所列的表上作判断。

### 8.1　共同减法给出对径处的一侧模

仍用 MX3 的 \(G\)，取全部奇方向，或 MX9 所保留的稳定谱带。对每个 \(d\le j\le2d\)，有
\[
 \boxed{\quad
       \|R_j-G\|^2=\|R_j\|^2-\|G\|^2
                    \le C p\,\frac{2d-j}{\ell}.
 \quad}                                                           \tag{MX43}
\]
左端是整场二范。等式是塔律。证明右端写 \(\widetilde T_t=e^{at}T_t\)。在 \([R/8,3R/4]\) 的真实步点上，
\[
        \|\widetilde T_t-\widetilde T_{t'}\|_{\rm HS}
                            \le C |t-t'|\sqrt\kappa .
\]
事实上对 \(z=E_i-a\ge-a\)，有
\(z^2 e^{-2tz}\le C_R e^{-Rz/8}(1-e^{-Rz/16})^2\)。右边求和只用 \(R/8,3R/16,R/4\) 三个共同减法的热迹，主项消去。逐根中值定理给上式，未对非整数步假定逐点正性。若直接估计归零热核的时间导数，会多出 \(a\sqrt h\)。

记 \(b=j\Delta,\ b_*=R/4\)，本小节 \(b_*\) 表时长。置
\(\widetilde J_b=\widetilde T_b M_v\widetilde T_b\)。MX4 的逐点界给 \(\|\widetilde J_b\|_{\rm HS}\lesssim\sqrt\kappa\)，也可用 \(\|\mathcal J_b\|\le T_{2b}\) 配 MX4 的外弧取 \(2b\)。又有
\[
       \|\widetilde J_b-\widetilde J_{b_*}\|_{\rm HS}
                         \lesssim |b-b_*|\sqrt\kappa .
\]
把左、右的热核分别改变一次即可。向量乘法的一侧例如有
\(\sum_i\|A M_{v_i} B\|_{\rm HS}^2\le\|B\|_{\rm op}^2\|A\|_{\rm HS}^2\)，由 \(\sum_i |v_i(x)|^2\le1\)，另一侧取伴随。设逐点
\(L_b(x,y)=\|\widetilde J_b(x,y)\|^2/\widetilde T_{2b}(x,y)\)，则 \(0\le L_b\le\|\widetilde J_b\|\) 逐点。于是
\[
  e^{aR}K\|R_j\|^2
     =\|\widetilde J_b\|_{\rm HS}^2
       +\iint(\widetilde T_{R-2b}-\widetilde T_{2b})L_b .
\]
第二项在对径为零，且沿全段绝对值至多 \(C|b-b_*|\kappa\)。第一项与对径处的差有同样上端。除以 \(e^{aR}K\) 得 MX43。没有对很小的逐点桥分母求导。

### 8.2　固定两片的整场遗忘量

设 \(\omega_{\rm 终}\) 为单链真实更新后的场，\(\omega_0\) 平衡。上列三种表均有
\[
            E\|G(\omega_{\rm 终})-G(\omega_0)\|^2
                              \le C p\lambda .                    \tag{MX44}
\]
冻结两墙时，\(R_{2d-m_*}\) 保持原值，两个边缘律都平衡，直接用 MX43 两次即可。对其余两种，取 \(1\le m\le d/2\)，在 \([2d-2m,2d]\) 中按 §3 取 \(m\) 个交错半宽，冻结组间距一格。记平均及平滑为 \(Z_m,Y_m\)。这里用单边原表。MX15 中的平方差之和可用
\(\|R_{2d-2m}\|^2-\|G\|^2\) 代替，乘 \(m^{-2}\) 后至多 \(Cp/(m\ell)\)。故
\[
 \mathscr E(Y_m)\lesssim p/(m\ell),\qquad
       \|Y_m-G\|^2\lesssim p m/\ell .                             \tag{MX45}
\]
后式还用 MX43 对平均内各项估计。

对预定表，用 MX21 的顺序乘积推导，有
\[
 \langle Y_m,(I-\mathcal P)Y_m\rangle
  \le\sqrt{r_*\mathscr E(Y_m)\,[\|Y_m\|^2-\|\mathcal P Y_m\|^2]}
  \le 2r_*\mathscr E(Y_m).
\]
最后一步用中括号至多为左边两倍。连续钟的相应上端为 \(t\mathscr E(Y_m)\)。两边缘平稳使 \(Y_m\) 的更新平方差期望恰为左边两倍。换回 \(G\)，取 \(m=\lceil\sqrt{r_*}\rceil\) 或 \(\lceil\sqrt{1+t}\rceil\)，由 MX45 得 MX44。小的固定 \(\lambda_0\) 保证 \(m\le d/2\)。这里直接估计任意扫描，未把非对称扫描的谱当成实谱。

### 8.3　保留平移不变信息仍能收费

设 \(\mathsf Z\) 为三位平坦中心作用群。点规作用恒略去。对两份预测，定义距离
\[
    d_{\mathsf Z}(g_1,g_2)=\min_{z\in\mathsf Z}\|g_1-zg_2\| .
\]
\(\mathsf V\) 与各 \(z\) 在规不变空间上交换。因为真平移只会把中心平坦代表改动一个点规余边界，中心是二阶，在半移奇向量空间有 \((z\mathsf V)^2=-I\)。因此每个 \(z\mathsf V\) 都是实正交反对称算子，
\[
  d_{\mathsf Z}\big(G(\omega_0),G(\mathsf V\omega_0)\big)
                      =\sqrt 2\,\|G(\omega_0)\| .                 \tag{MX46}
\]
若只用点规，可直接改用半移和普通范数，右端改为二倍。若允许中心对齐，单独的半移变号可能被中心抵消，四分之一平移避免了这一点。

由 MX4、MX6，可固定一个小 \(\theta>0\)，使
\(\Pr(\|G(\omega_0)\|>\theta)\asymp p\)。在 MX42 的两路径实验中用事件
\[
 D=\{\text{标记齐全},\ \|G(\omega_0)\|>\theta,\quad
       d_{\mathsf Z}(G(\omega_0),G(\omega'_{\rm 终}))\le\theta/2\} .
\]
实验律下由复制和 MX44，\(\mathbb P(D)\ge cp-Cp\lambda-o_{\rm orig}(1)\)。比较律下，给第一起点后，第二条链的群不变终点测试仍等于真热浴从 \(\mathsf V\omega_0\) 出发的结果，按 §5.5 倒推。即使两墙在整场变换下移动，冻结表的原边位置固定，倒推照样成立。对真实第二链，起点的无条件分布是平衡分布，故 MX44 适用。在 \(D\) 上由三角不等式和 MX46，第二链的起终点轨道距离至少为 \((\sqrt2-1/2)\theta\)，因此
\[
                         \mathbb Q(D)\le Cp\lambda .
\]
先取小 \(\lambda_0\)。连续钟的未齐全项可按每个固定前缀取到小于 \(cp/4\)，预定表无此项。按 MX27，更换似然门槛为 \(\log(1/\lambda)-C_0\) 即得 MX42。真实第一链起点和终点的 \(G\) 范数都至少为 \(\theta/2\)，故 MX10 给附加要求。对 MX29a 的检验，令 \(p_i,q_i\) 为标记步的两份轨道密度。还得到均值必要条件
\[
 E_{\mathbb P}\sum_{\rm 标记}\int p_i\log(p_i/q_i)\,dx
              \ge c p\log(1/\lambda)-C p .                        \tag{MX47}
\]
左边是两路径的 KL，链式法则和轨道平均给等式。按 \(D,D^c\) 作 Jensen 压到二点 KL，第一项用 \(\mathbb P(D)\gtrsim p\)、\(\mathbb Q(D)\lesssim p\lambda\)，第二项至少 \(-\mathbb P(D)\ge-Cp\)。普通复制用真实单边密度取代两份轨道密度。

MX42 的裸尺度发散本身只反映固定正时距信号在短更新下的保持。别的有非平凡动量的模型也可能产生这种现象。作为本分支的否证，需核查相应的概率尺度、名单或同一历史的长盒量词。与 MX1 相比，长达任意固定扩散时间的 \(\log h\) 下端仍需独立起点。

### 8.4　不跑链的四片和单步面权版本

取 \(1\le m_*\le\lambda_0\ell\)，写 \(j=2d-m_*,\ b=j\Delta,\ a_*=m_*\Delta\)。在同一份普通场读
\[
         A=X_{-j},\quad B=X_j,\quad x=X_{-2d},\quad y=X_{2d}.
\]
对各平坦中心号 \(z\)，令
\[
  I_z=\log\frac{T_{a_*}(A,x)\,T_{a_*}(y,B)}
                  {T_{a_*}(z\mathsf V A,x)\,T_{a_*}(y,z\mathsf V B)} .
\]
则
\[
 \boxed{\quad
 \Pr_\rho\left\{\min_z I_z\ge\log(\ell/m_*)-C,\ 
                                      \mathcal A_H\right\}\ \ge c p .
 \quad}                                                          \tag{MX48}
\]
各片的点规值可任意换，因为每条真弧两端各自规不变。所有标量归一相消。校准可用本圆的对径两片表和正谱开根，或直接用 \(2a_*\) 圆的对径两片表逐点开根。

实际四片密度是
\[
 K^{-1}T_{2b}(A,B)\,T_{a_*}(A,x)\,T_s(x,y)\,T_{a_*}(y,B) .
\]
固定 \(A,B\) 后，只把右边两段短弧接到 \(z\mathsf V A,z\mathsf V B\) 上，仍是概率密度。因为对 \(x,y\) 积分得到的外弧核是 \(T_{s+2a_*}(z\mathsf V A,z\mathsf V B)=T_{s+2a_*}(A,B)\)。所得比较律记为 \(Q_z\)。按普通律，
\[
 D_*=\{\|R_j(A,B)\|>\theta,\quad
              \|G(x,y)-R_j(A,B)\|\le\theta/2\}
\]
的概率至少 \(cp\)。这里用 MX4、MX6、MX43 和小的固定 \(\theta,\lambda_0\)。在 \(Q_z\) 下，\((z\mathsf V A,z\mathsf V B,x,y)\) 服从普通四片律。由 MX46 和 MX43，\(Q_z(D_*)\le Cp m_*/\ell\)。换测度、对八个号取并，再用 \(D_*\) 上 \(\|G\|\ge\theta/2\) 及 MX10 即得 MX48。这里同时比较八种接法，未把中心平均后的同一读数算八次。

特别 \(m_*=1\) 时，单步热核中两张空间片的面权在比值内抵消。若 \(u_v\) 是一跳的时间边，定义
\[
 S(A,x;u)=\sum_{e=(v,w)}\operatorname{Re}
                        (A_e u_w x_e^{-1}u_v^{-1}) .
\]
求和取全部正空间边，实部指基本表示半迹。对时间边积分后所剩因子正是 \(\int e^{\beta S(A,x;u)}\prod_v du_v\)。因此 MX48 直接限制两份这样的三维积分的乘积。还可**不做积分**。将第一条短弧按 \(A\) 到 \(x\) 的方向读取时间边 \(u\)，反向跳时取逆。另一条按 \(B\) 到 \(y\) 读为 \(v\)。在 MX48 中可把 \(I_z\) 换成
\[
 \beta\big[S(A,x;u)+S(B,y;v)
          -S(z\mathsf V A,x;u'_z)-S(z\mathsf V B,y;v'_z)\big].
                                                                    \tag{MX49}
\]
其中给定四张片后，\((u'_z,v'_z)\) 可取 \((u,v)\) 的任一预选保积 Haar 变换，包含恒等、逐点左右乘和置换。参数允许依四张片。因为把两跳的时间边保留在密度内，变换后的比较项对两跳积分仍给同一 \(Q_z\) 的四片边缘，故 \(D_*\) 的估计和换测度证明不变。若按实际抽到的时间边另挑最小代价，必须检验所用的变换整体保测度。对固定有限份候选也可按份额分摊比较律，门槛另减候选数的对数。

MX49 只查两层时空面。有些接法即使在普通场上也会付出随面积增长的代价。只说明典型代价比门槛大，不能区分坏列。作为充分反查，需找到一个允许的接法和上端使 MX48 所要求的尾部不足，或还利用同时的整圆稀有性。

### 8.5　在同一份场上要求一批位置都达标

令 \(G[q]\) 为把 MX3 的中点及两端同时沿物理时间平移 \(q\) 格所得的向量。对 \(|q|\le d\)，有
\[
                  \|G[q]-G[0]\|^2\lesssim p\,|q|/\ell .           \tag{MX50}
\]
确实，\(V_q=R_{2d-|q|}\) 以原点为中点。新端片都在它的条件弧外或弧端。把 \(V_q\) 向新两端作条件平均，得到
\(\bar G_q=E[v(X_0)\mid X_{q-2d},X_{q+2d}]\)。它与 \(G[q]\) 具有同一个对径分母，分子把两段等长变成 \(R/4\pm q\Delta\)。由 §8.1 的向量夹核估计，分母与联合密度抵消后
\(\|\bar G_q-G[q]\|^2\lesssim p(q/\ell)^2\)。因 \(\|G[q]\|=\|G[0]\|\)，正交投影给
\[
  \|V_q-\bar G_q\|^2
      =\|V_q\|^2-\|\bar G_q\|^2\lesssim p\,|q|/\ell ,
\]
末式用 MX43 以及两预测的范数均为 \(O(\sqrt p)\)。再用 MX43 比 \(V_q,G[0]\) 即得 MX50。

例如对 MX49 的单步面权，把两跳及其所用的片都沿时间移动 \(q\) 格，记所得八个量为 \(I_z[q]\)。任选固定 \(0<\eta<1\)，存在固定 \(0<\rho_\eta<1/8,\ C_\eta<\infty\)，使
\[
 \boxed{\quad
 \Pr_\rho\!\left\{\mathcal A_H,\quad
 \frac{\#\{|q|\le \rho_\eta\ell:\ \min_z I_z[q]\ge\log\ell-C_\eta\}}
      {2\lfloor\rho_\eta\ell\rfloor+1}\ge1-\eta\right\}
                  \gtrsim_\eta p .
 \quad}                                                          \tag{MX51}
\]
各移位可以各自预选 MX49 允许的变换。用 \(\|G[0]\|>3\theta\) 作为初始事件，其概率 \(\gtrsim p\)。在该事件内，第 \(q\) 处 MX48 的 \(D_*\) 失效至多损失 \(C p(|q|+1)/\ell\)，由 MX50、MX43 和固定 \(\theta\) 得出。在 \(D_*\) 上面权门槛失败至多再损失 \(C p e^{-C_\eta}\)，由 MX48 的八次换测度。对 \(q\) 平均，再用 Markov，先取足够小的 \(\rho_\eta\) 及足够大的 \(C_\eta\)。最后 MX10 付 \(o(p)\) 即得。这是对一份普通场中占固定比例的许多实际位置的要求，未假设这些事件独立。将时间步距一改为 \(m_*\le c_\eta\ell\) 时，MX48 的核版本也有同样结论，门槛换为 \(\log(\ell/m_*)-C_\eta\)，平均误差中将一换为 \(m_*\)。

## 9　两项反查和三类物理对照

### 9.1　只记两份预测都很大，会丢掉方向

在计数底测度下取 \(h-2\kappa\) 个单点和 \(\kappa\) 对点，\(\kappa\to\infty,\ \kappa=o(h)\) 均为整数。半移交换每一对。单点的热半群取恒等，每一对取 \(P_++e^{-t}P_-\)，合成 \(T_t^0\)。全体均匀投影为 \(J\)。用 \(\nu=h^{-3}\) 改成
\[
       T_t=e^{-\nu t}T_t^0+(1-e^{-\nu t})J .
\]
这是严格正半群，\(K_t=1+(h-\kappa-1)e^{-\nu t}+\kappa e^{-(1+\nu)t}\)，\(M_t=\kappa e^{-(1+\nu)t}\)。取 \(a=0\) 即满足 MX2 的数值条件。

MX3 的 \(v\) 在第 \(i\) 对上是 \(\pm e_i\)，单点为零。对径两端若是同一对内的同一个点，\(G\) 是同号 \(e_i\) 乘 \(\operatorname{sech}(R/4)+o(1)\)，代入两点桥即得。两端是同对异号或同一单点时预测为零。跨分量的总概率至多 \(h^2[(1-e^{-\nu R/2})/h]^2/K=O(h^{-7})\)。于是固定足够小的 \(\delta>0\)，两份独立场有
\[
 \Pr(\|G\|>\delta,\|G'\|>\delta)\asymp\kappa^2/h^2,\qquad
             \Pr(\langle G,G'\rangle>\delta)\asymp\kappa/h^2 .
\]
后一事件需选到同一对同号点。MX26 的二阶规模在这些转移条件下可以达到。仅凭两份场进入同一名单不保留这个倍率。

### 9.2　为何单片名单的质量没有写成 \(O(\kappa/h)\)

把 [#111 CUT §3](../physical-cut111/CUT.md) 的两类切换改为不对称。在 \(A_i^\pm,B_i^\pm\)，\(1\le i\le N\)，令 \(\tau=(\log N)^{4/3},\ \rho_*=N^{-1/2}\)。\(A\) 内按速率 \(\tau\) 保符号、均匀重抽下标，\(B\) 内按同速保下标、均匀重抽符号。两类间保持下标、均匀重抽符号，\(A\) 到 \(B\) 速率一，反向速率 \(\rho_*\)。半移交换符号。各 \(A\) 点的平稳质量是各 \(B\) 点的 \(\rho_*\) 倍。以这份可逆质量开根作相似变换，计数测度上得到严格正的对称热半群。

奇能量为 \(1,1+\tau,\rho_*+\tau\)，重数各为 \(1,N-1,N\)。偶下标均匀方向的能量为 \(0,1+\rho_*\)。其余 \(N-1\) 份偶块的正生成元和低根为
\[
 \begin{pmatrix}1+\tau&-\sqrt{\rho_*}\\-\sqrt{\rho_*}&\rho_*\end{pmatrix},
 \qquad
 \lambda_-=\rho_*-\frac{2\rho_*}
      {\sqrt{(1+\tau-\rho_*)^2+4\rho_*}+1+\tau-\rho_*}.
\]
故取 \(a=\lambda_-\sim\rho_*\to0,\ h=N,\ \kappa=1\)，每个固定 \(t>0\) 有 \(e^{at}K_t=N+O_t(1)\)，\(M_t=e^{-t}+o(1)\)。偶低根的 \(A,B\) 坐标比是 \((\rho_*-\lambda_-)/\sqrt{\rho_*}\sim\sqrt{\rho_*}/\tau\)。只算该根，便有 \(T_R(A_i^\pm,A_i^\pm)\gtrsim\rho_*/\tau^2\)。而唯一低奇根 \(\psi\) 在 \(A\) 上有 \(\psi^2=1/(2N)\)，在 \(B\) 上为零。任何普通单片质量 \(O(1/N)\) 的集合，所收 \(\psi^2\) 都只有
\(O(\tau^2/(N\rho_*))=o(1)\)。即使共同减法下的首指数趋零，单片和两片的尺度仍需分开。这两例只有一张空间表，没有跨轴历史、基本表示 Wilson 作用或四维原边热浴。

### 9.3　物理限序

沿用 [#106 的真紧圆和通量约定](../../2026-12-14/physical-neutral106/CONTROLS.md)、[#120 §9](../physical-group120/README.md)、[#135 T §8](../physical-torus135/README.md) 及 [#118 C39](../physical-cross118/README.md)。各模型以自己基准时长及其倍数记 \(K(i)\)，用 \(X=K(1)^2/K(2)\) 和 \(1+V_{\rm th}/X=K(1)K(3)/K(2)^2\) 检查热迹入口。

1. **紧 \(U(1)\) 和三色 Maxwell。** 真紧 \(U(1)\) Wilson 及其三份独立副本，系数 \(B_0\log(1/a_{\rm lat}), B_0>8\)，固定物理盒先加细。平坦角使 \(X\to\infty\)，标准盒磁片给
   \[
    \limsup\frac{K(2)}{\sqrt{K(1)K(3)}}\le
      \left(\frac{2\sqrt{v_1v_3}}{v_1+v_3}\right)^{2b}<1,\qquad
                 v_i=\coth(\pi i/32),\quad b=1,3 .
   \]
   有界 S1 失败。上述 \(S^3\) 单边公式也不能搬到 \(S^1\)。

   三色 Maxwell 固定 \(g_{\rm em}>0\)，保留整数电磁通量，先取时间 \(\rho x\)。记 \(\Theta(s)=\sum_{j\in\mathbb Z}e^{-\pi s j^2}\)，\(\mathcal Z_d(\rho)=\prod_{0\ne j\in\mathbb Z^d}(1-e^{-2\pi\rho|j|})^{-6}\)。方盒 \(x=Y\to\infty,\ Z\) 固定时，
   \[
      K(1)\sim (x/(\rho Z))^3\mathcal Z_2(\rho),\qquad
      1+V_{\rm th}/X\to
           \frac{64}{27}\frac{\mathcal Z_2(\rho)\mathcal Z_2(3\rho)}
                                {\mathcal Z_2(2\rho)^2}>1 .
   \]
   故即使大量根在全零行也进不了 §7。固定横长 \(Y,Z\)，只令 \(x\to\infty\) 时
   \[
       K(1)\to\mathcal Z_1(\rho)
         \prod_{s\in(Y/Z,Z/Y)}
          [\Theta(\rho g_{\rm em}^2 s)\Theta(\rho g_{\rm em}^{-2}s)]^3 .
   \]
   两个比值相同也各取一次，\(X\) 有界，单光子 \(xE=2\pi\) 也不满足 T1。若改成固定时间再伸长，\(\log X,\log(1+V_{\rm th}/X)\) 在这两种形状分别为 \(x^2,x\) 阶。四边同比放大时 \(K,X\) 不变。
2. **四维共形。** 若固定形状同放大趋向一张含真空和正能级的有限归零热迹，\(X\) 有界，严格对数凸给 \(V_{\rm th}/X\) 的正极限。没有假定某具体理论具有这样的固定点。
3. **固定 \(Z_c\) 和三维 Ising。** 四维热临界固定物理 \(Z_c=1/T_c\) 时 \(Z_c/u_m\to0\)，一条轴脱离正紧形状，不能使用这里的换轴输入。三维最近邻铁磁 Ising 在 \(2s\times R'\times R'\) 周期盒固定 \(s\ge6,\ 0<\beta<\infty\)，含固定临界值，先令 \(R'\to\infty\)。C39 的片间亲和度 \(\alpha_{R'}\le e^{-c_{\beta,s}^2 (R')^2/72}\) 已使 \(X\ge K(1)\ge\alpha_{R'}^{-2/3}\)，在一般正耦合也成立。此限序下，固定 \(t=A(2s)^2\) 的速率一时钟刷新两张指定片上全部自旋的概率为 \((1-e^{-t})^{2(R')^2}\to0\)。§5.1 的先细格后放大在这里尤其不能省略。三维自旋反号与本文的真实空间半移也须区分。

本页给出的排除条件是 MX28、MX29、MX35、MX40、MX42、MX48 与 MX51 各自下端的反向上界。原作用上只在 §5.4 的小裸系数范围核实了一个上界。尚未在目标历史的 \(\beta\to\infty\) 上排除这些尾部，也未从原场验证 S1、P1b 或共同四维正隙。

## 10　复算与交接

在项目根运行 [check.py](check.py)。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-mixing136/check.py
~~~

使用 Python 标准库和 NumPy，本次 NumPy 为 1.26.4。伪随机种子固定为 \(1361216\)。不读外部数据，不写文件。脚本给出以下有限核对。

* 对有不动点、半移点对及四分之一移轨道的正核，逐项检查奇偶分解、预测协方差、带压缩、两类首达估计、嵌套条件期望和改接短弧。不同长度与有限平移缝单独求和，核对 MX30–41 的有号和无号权、谱序、同一周长上的反射平方范数及受限 \(1-P\) 块的平方迹。
* 枚举 \(2^{16}\) 个周期自旋构形，按真实条件核求平滑、截断及杀死更新。另在 168 点周期链的线性空间中核对奇偶分组的投影矩阵、乘积传播半径及 MX41a 的二项尾。两份四点链合计 16,384 条联合路径，以有理数逐条检查密度比，并按起点检查指数矩与比较律的第二终点分布。
* 在 \(4^4\) 原格的一份单位四元数场上逐边核对六条同向旁路与 Wilson 面权，另改动两条边逐一比较全场作用差，检查两棵生成树和每张基本面的分组。在 \(Q_8\) 子群上用有理数复算不同稳定子下的轨道似然和时间边的保测度换元。对 \(S^3\) 条件核，独立比较球面积分求积和级数，检查曲率及指数矩代价。
* 两个抽象例子分别由点对热核和原始生成矩阵算起。物理对照核对真紧圆的分量公式、两种长盒的 Maxwell 截断积、共形热迹样表和固定短边的有场链。未对临界指数或无限积余项做数值认证。

本次通过 1,062,975 项标量检查，矩阵逐元素计数。其中浮点等式用绝对差，单侧上端只计正的越界量，再除以两侧绝对值和一的最大值。最大归一误差 \(1.49103\times10^{-13}\)，门槛 \(3\times10^{-11}\)。16 点链的 MX15 左端为 \(0.0320101444304\)，平滑后能量为 \(0.021403291823\)。复算检验有限恒等式和具体样本，未模拟目标 Wilson 连续历史或代替无穷限序证明。

下一步若从原作用检验 MX28，可把八组再按最后两片的生成树拆开，先配树边，再在非树边只记 MX29a 的轨道代价。若只取单份场，MX42 允许从它的四分之一平移像开始配对，冻结内侧墙的版本不限预热次数。这些奇方向试验需要足以分辨 \(\kappa/h\) 级尾部的上端。无缝全零行的 MX40 还需分辨 \(L/h\) 级尾部。只验证典型值、每边平均或较粗的固定概率尾，均不足以排除目标分支。
