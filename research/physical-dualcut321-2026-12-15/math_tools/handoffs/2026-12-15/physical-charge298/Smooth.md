# 第 298 轮高频补证　同一批面力沿两条预留线的联合平滑

2026-12-30。沿 [#298 单组定义](Charge.md)及 [#298 两条预留线](Gap.md) 的几何。每条线上插入**完全相同**的 \(h_t=(1+X_t)/\sqrt{1+|X_t|^2}\)。把预留线的真积从各自右端除掉，所得单位方向对记为 \(F=(Z,Z')\)。记 \(\mathcal B\) 为除所选键及两条预留线外的全部原场，\(\mathcal O\) 再给两条预留线。下文的 \(p_{\mathcal O}\) 是相对双份概率 Haar 的条件密度。

**结论。** 固定 \(0<\tau_0\le \tau=q/(6\beta m)\le T\) 和导数阶 \(r\ge0\)。设 \(k_\tau\) 为单位三球上生成元 \(\Delta/2\) 的热密度，\(K_\tau=k_\tau\otimes k_\tau\)。当 \(q\ge C_r\beta,\ \beta\ge\beta_0\)，在 \(\bar\delta\le1/16\) 的每份 \(\mathcal B\) 上有
\[
 \boxed{\quad
 E\big[\|p_{\mathcal O}-K_\tau\|_{C^r}^2\mid\mathcal B\big]
 \le C_{r,\tau_0,T}\big(\bar\delta^2+\beta/q\big).
 \quad}                                                        \tag{S1}
\]
这里唯一还要平均的是两条预留线。对普通四维纯 Wilson 原场，还可去掉对 \(\bar\delta\) 的筛选，得到
\[
 \boxed{\quad
 E\|p_{\mathcal O}-K_\tau\|_{C^r}^2
 \le C_{r,\tau_0,T}\big(\beta^{-2}+\beta/q\big).
 \quad}                                                        \tag{S2}
\]
因此 \(\beta\to\infty,\ q/\beta\to\infty\) 时，给同一份 \(\mathcal O\) 后的平均 TV 至多 \(C_{\tau_0,T}(\beta^{-1}+\sqrt{\beta/q})\)。只取 TV 时，(S1) 加 [#298 (8)](Charge.md) 已够。由 \(K_\tau\) 的一致正下端和 \(D(p\Vert K)\le\int(p-K)^2/K\)，(S2) 还给同阶的正向熵及 \(I(F;\mathcal O)\) 上端。反向熵有支撑障碍。

[增长分段、截断与条件信息量](Cutoff.md) 给出加强。对任意固定 \(K,r\)，可把 \(1+j+k>A_{K,r}\sqrt{\log m}\) 的整个 \(C^r\) 加权 Fourier 尾在均方根下压到 \(m^{-K}\)，无 \(\beta,m\) 的额外相对速率假设。[速度检验](Sharp.md) 在相距两格的实际 Wilson 几何给出匹配下端。

关键是只在选键所给的球面方向上分部。写 \(h_t=\cos\theta_t+n_t\sin\theta_t\)，令 \(A_t,B_t\) 是两条分别含有 **此前所有插入** 的实际前缀的伴随旋转。球面角导数的端点协方差为
\[
 C=\sum_t\sin^2\theta_t
 \binom{A_t}{B_t}(I-n_tn_t^\top)\binom{A_t}{B_t}^{\!\top}.
\]
先固定**全部** \(X_t\)，则 \(A_t,B_t\) 沿隔开 \(16\beta\) 步的时标分别有条件 Haar 密度常数上界。对每一固定单位向量 \((u,v)\in\mathbb R^6\)，\(A_t^\top u+B_t^\top v\) 投在 \(n_t^\perp\) 中一根预定轴上的小区间概率至多区间长度的常数倍。取任意固定多枚分离时标，用 [#298 (18)](Heat.md) 的倒数矩消去 \(\sin\theta_t\) 的分母。若 \(C\) 近奇异则正比例时标同时小。数时标并对六维单位球作网，得 \(E[\lambda_{\min}(C)^{-p}\mid\mathcal B]\le C_{p,\tau_0,T}\)，条件 \(q\ge C_p\beta\)。固定 \(\mathcal O\) 分部时没有挪动任何一根预留键。

## 1　记录、几何和高频命题

四维普通周期各向同性基本表示纯 \(SU(2)\)，各周期至少四，正边概率 Haar，反向取逆，每正面一次，权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。在时间一周内预置一段。选 \(q\) 个实测层，每层 \(m\) 根正时间键，另留两条各走全段的不同时间直线。每层所有这些键合并后互不共面。可有未测空档，各实测层及直线上各步都不重复。用同一空间片根和真实片内接头定义 [#298 (2)–(3)](Charge.md) 的 \(X_t\)。两条线的第 \(t\) 步分别写成 \(R_t,R'_t\)，各自包含一根预留键和到共同根的实际片内接头。点表预置，接头预置或仅依据 \(\mathcal B\) 选取。未测层置 \(h_t=1\)。全段方向是
\[
 Z=\left(\prod_t^{\rm ord}h_tR_t\right)
       \left(\prod_t^{\rm ord}R_t\right)^{-1},\qquad
 Z'=\left(\prod_t^{\rm ord}h_tR'_t\right)
       \left(\prod_t^{\rm ord}R'_t\right)^{-1}.                   \tag{S3}
\]
各自仅在本线末端消去实际后缀。若一次读数还保留原始端框架，目标须分别右乘两条真实纵线。

给 \(\mathcal B\) 后，未给边各自服从六钉律且相互独立。记 \(d=(6\beta m)^{-1}\)，\(\delta_t\) 如 [#298 (6)–(7)](Charge.md)，\(\bar\delta=q^{-1}\sum_t\delta_t\)，求和限于实测层。两者均由 \(\mathcal B\) 确定。各 \(X_t\) 独立且旋转不变，进一步给预留键也保持。写 \(\theta_t=\arctan |X_t|\)，\(s_t=\sin\theta_t\)，方向为 \(n_t\in S^2\)。给半径时方向独立均匀，零半径可增添无效的独立方向。只需
\[
 E[X_tX_t^\top\mid\mathcal B]=d(1-\delta_t)I,\qquad
 E[|X_t|^4\mid\mathcal B]\le C d^2,\qquad
 L_t:=E[\max(1,\sqrt d/s_t)\mid\mathcal B]\le C
             \quad(\delta_t\le1/4).                              \tag{S4}
\]
最后一项用 \(s_t\ge |X_t|/\sqrt2\) 和 [#298 (18)](Heat.md)。零钉的异常情形在第 6 节用于原场平均时单列处理。

令 \(\Pi=\pi_j\otimes\pi_k\) 为双群不可约表示，\(\Lambda=j(j+2)+k(k+2)\)，\(J=1+j+k\)。Fourier 约定为 \(\hat P=E[\Pi(F)\mid\mathcal O]\)。对一段连续子区间 \(I\)，在 (S3) 只乘该段并重新从单位起算，得 \(\hat P_I\)。令该段有 \(b\) 个实测层，内有一份 \(\mathcal B\) 指定的表 \(G\) 含 \(g\) 个实测层，满足 \(gd\ge a>0\)。先只取表上 \(\delta_t\le1/4\)。下两节证明
\[
 \left(E[\|\hat P_I\|_{\rm op}^2\mid\mathcal B]\right)^{1/2}
      \le C_{a,T}J^{-1},\qquad  g\ge C_*\beta.                    \tag{S5}
\]
在 \(\bar\delta\le1/16\) 时至少 \(3q/4\) 层合格。逐段各付一次 (S5)，即可给整段任意固定阶的高频尾。

## 2　分离时标控制端点导数的最小特征值

本节在一段 \(I\) 内从头起算，\(\mathcal B\) 固定。右平移到单位元来识别端点切空间与 \(\mathbb R^6\)。在第 \(t\) 个方向上取三个旋转向量场
\[
 D_{t,l} n_t=e_l\times n_t,\qquad 1\le l\le3.
\]
角导数矩阵 \(H\) 以 \(H_i=(D_iF)F^{-1}\) 为列，\(i=(t,l)\)。令
\[
 A_t=\operatorname{Ad}\left(\prod_{\nu<t}^{\rm ord}h_\nu R_\nu\right),
 \quad B_t=\operatorname{Ad}\left(\prod_{\nu<t}^{\rm ord}h_\nu R'_\nu\right),
 \quad Q_t=\binom{A_t}{B_t},\quad P_t=I-n_tn_t^\top .
\]
由于 \((D_i h_t)h_t^{-1}=s_t(\cos\theta_t I+s_t[n_t]_\times)D_i n_t\)，括号在 \(n_t^\perp\) 上正交，且 \(\sum_l(D_{t,l}n_t)(D_{t,l}n_t)^\top=P_t\)，故
\[
 C=HH^\top=\sum_{t\in I}s_t^2 Q_t P_t Q_t^\top,\qquad
 C\ \succeq\ gd C_0,\quad
 C_0=\frac1g\sum_{t\in G}w_t Q_t P_t Q_t^\top,\quad
 w_t=\min(1,s_t^2/d).                                            \tag{S6}
\]
这里的 \([n]_\times\) 表示 \(v\mapsto n\times v\)。特别 \(0\preceq C_0\preceq2I_6\)。

**预留线上的转动。** 暂时再给全部 \(X_t\)。每一条线沿至少 \(h=\lceil16\beta\rceil\) 个纵步，即使在各步之间插入任意已知单位元，群积的条件 Haar 密度至多绝对常数。确实 [#288 D1](../physical-tube288/Density.md) 的单键估计给出第 \(l\) 个系数的算子范至多
\[
 (1+l(l+2)/(6\beta))^{-h/2}\le (1+l(l+2)/6)^{-8}.
\]
固定因子酉，乘上 \((l+1)^2\) 后可求和。两条线有独立的未给键，故进一步给此前的两段前缀后，再等 \(h\) 步，两只新前缀仍各有这一条件上界且条件独立。推前到伴随旋转时也保持 Haar 密度上界。

固定 \(z=(u,v)\in S^5\)。在 \(n_t^\perp\) 取一根已知单位轴 \(\xi_t\)。若 \(|u|\ge1/\sqrt2\)，在 Haar 旋转下 \(\xi_t\cdot A_t^\top u\) 均匀于 \([-|u|,|u|]\)。先给 \(B_t\) 后投影，或在 \(|v|\) 较大时交换两只前缀。对距段首及上一指定时标至少 \(h\) 个纵步的时标 \(t\)，有
\[
 \Pr\!\left\{w_t|P_t Q_t^\top z|^2\le 10\varepsilon
       \mid\mathcal B,(X_\nu)_\nu,\text{前一指定时标之前的预留键}\right\}
 \le C\sqrt\varepsilon\, w_t^{-1/2}.                             \tag{S7}
\]
上一指定时标自己的预留键仍未用。依次条件化，再对 \(X\) 积分，任意 \(K\) 个这样隔开的时标同时小的概率至多
\[
        (C\sqrt\varepsilon)^K\prod_{i=1}^K L_{t_i}.
\]
这里用到 \(w_t^{-1/2}\) 只依赖本层半径。前缀的不同时间值不要求独立。

**计数。** 取 \(K=24,\ g\ge8(K+1)(h+1)\)。若 \(z^\top C_0z\le5\varepsilon\)，则 \(G\) 至少半数时标满足 (S7) 左端事件。按任意顺序挑 \(K\) 个，每次除去距段首不足 \(h\) 步和距此前所挑任一时标不足 \(h\) 步的选项，至少仍有 \(g/4\) 个。按时间排好序，得到至少 \((g/4)^K/K!\) 个元组。若 \(\lambda_{\min}(C_0)\le\varepsilon\)，在 \(S^5\) 的一张 \(\varepsilon\) 网中必有这样的 \(z\)，因为 \(\|C_0\|\le2\)。取网点数至多 \((1+2/\varepsilon)^6\)，对 \(0<\varepsilon\le1\) 用元组数的期望及并集界，得
\[
 \begin{split}
 \Pr\{\lambda_{\min}(C_0)\le\varepsilon\mid\mathcal B\}
    &\le C\,\varepsilon^{6}\,\mathcal H_I,\\
 \mathcal H_I&=1+g^{-K}
    \sum_{\substack{t_1<\cdots<t_K\\t_i\in G}}\prod_{i=1}^K L_{t_i},\\
 E[\lambda_{\min}(C)^{-4}\mid\mathcal B]&\le C_a\,\mathcal H_I .
 \end{split}                                                     \tag{S8}
\]
求和可包含未隔开的元组，因为只在放大右端时才加入它们。末行用 (S6) 及 \(gd\ge a\)。当 \(G\) 每层满足 (S4) 的最后一项，\(\mathcal H_I\) 有绝对上界。若需固定 \(p\) 次倒数矩，改用 \(K>2(p+6)\) 即可。第 6 节还会使用允许 \(L_t\) 不一致有界的 (S8)。

## 3　给完整 \(\mathcal O\) 后只做一次球面分部

此处固定预留键和半径。方向 \(n\) 的概率测度是 \(b\) 份均匀球面之积。设 \(\mathcal D U=\sum_iD_iU_i\)。对光滑实向量场 \(U=(U_i)\) 有不随 \(b\) 增长的界
\[
 E_n|\mathcal D U|^2
       \le C E_n\!\left(\sum_i|U_i|^2+\sum_{i,j}|D_iU_j|^2\right).
                                                                    \tag{S9}
\]
每个 \(D_i\) 对均匀球面积分反自伴，分部两次给左端
\[
 \sum_{i,j}E_n[(D_jU_i)(D_iU_j)-U_i[D_i,D_j]U_j].
\]
不同层的括号为零，同一层有 \([D_{t,l},D_{t,m}]=-\sum_k\epsilon_{lmk}D_{t,k}\)，可作用在坐标 \(n_t\) 上直接验证。每个 \(U_{t,l}\) 在括号和中出现两次，每个 \(D_{t,k}U_{t,m}\) 至多一次。因此该和的绝对值不超过 \(\sqrt2\,E_n[\|U\|\|DU\|_{\rm HS}]\)。特别有
\[
      E_n|\mathcal D U|^2\le E_n\|U\|^2+\tfrac32 E_n\|DU\|_{\rm HS}^2 .
\]
直接略去括号的等式会错，见第 8 节的整数复算。

记 \(\lambda=\lambda_{\min}(C)\)，\(S=\sum_{t\in I}s_t^2\)。矩阵导数满足
\[
 \|H\|_{\rm HS}^2=4S,\qquad
 \sum_i\|D_iH\|_{\rm HS}^2\le C(S+S^2),\qquad
 E[e^S\mid\mathcal B]\le \exp(3(e-1)T).                            \tag{S10}
\]
同层二次角导数有上界 \(Cs_t\)。早层 \(v<t\) 只通过 \(A_t,B_t\) 生效，\(D_{v,l}\) 作用在第 \(t\) 层的列上至多 \(Cs_vs_t\)。晚层给零。指数矩用 \(0\le s_t^2\le1,\ E[s_t^2\mid\mathcal B]\le3d\) 和独立性。

对六维单位向量 \(e\) 和 \(\eta>0\)，置 \(M=(C+\eta I)^{-1}\)，取 \(U=H^\top M e\)。角变量上处处光滑。由 (S8)，几乎处处 \(\lambda>0\)，此时
\[
 \begin{split}
 \|U\|&\le\lambda^{-1/2},\\
 D_iU&=(I-H^\top M H)(D_iH)^\top M e-H^\top M(D_iH)U,\\
 \|D_iU\|&\le2\lambda^{-1}\|D_iH\|_{\rm HS}.
 \end{split}                                                      \tag{S11}
\]
用到 \(0\preceq H^\top M H\preceq I\) 和 \(\|H^\top M\|\le\lambda^{-1/2}\)。故 (S8)–(S10) 与 Cauchy 给出
\[
 E[|\mathcal DU|^2\mid\mathcal B]\le
 C E[\lambda^{-1}+\lambda^{-2}(S+S^2)\mid\mathcal B]
 \le C_{a,T}\mathcal H_I^{1/2}.                                  \tag{S12}
\]
左端的分部在各份 \(\mathcal O\) 上已分别完成，最后才对半径和预留键平均。

具体地，\(D_i\Pi(F)=d\Pi(H_i)\Pi(F)\)。在 \(n\) 上分部并恢复半径，得
\[
 E[d\Pi(CM e)\Pi(F)\mid\mathcal O]
       =-E[(\mathcal D U)\Pi(F)\mid\mathcal O].
\]
右端算子范平方至多 \(E[|\mathcal DU|^2\mid\mathcal O]\)。只需 \(\mathcal H_I<\infty\)。由 (S8) 与条件期望的塔性质，给 \(\mathcal B\) 后几乎每份 \(\mathcal O\) 均有 \(\Pr(\lambda=0\mid\mathcal O)=0\)。令 \(\eta\downarrow0\)，左端由 \(\|CM\|\le1\) 支配收敛到 \(d\Pi(e)\hat P_I\)。在 \(\mathcal B\) 下用 Fatou，再对六根正交轴求和，用 \(\sum_e d\Pi(e)^*d\Pi(e)=\Lambda I\)，得
\[
 E[\|\hat P_I\|_{\rm op}^2\mid\mathcal B]
       \le C_{a,T}J^{-2}\,\mathcal H_I^{1/2}.                     \tag{S13}
\]
平凡表示直接用一。由此得到 (S5)。整个证明只对球面微分，既不用对半径分布求导，也没有给 \(\mathcal O\) 后再抽一条预留线。

## 4　与固定表示的误差衔接

以下给出一条只需二阶矩消去交项的估计，便于说明高频界能保留的速度。在一段内按时序重标实测层为 \(t=1,\ldots,b\)。令 \(V_t,V'_t\) 为**未插入** \(h_\nu\) 的两条线在第 \(t\) 层之前的前缀，包含空档。置 \(G_t=\operatorname{Ad}(V'_tV_t^{-1})\)。给 \(\mathcal O\) 后，第一个增量 \(V_th_tV_t^{-1}\) 与 \(h_t\) 同分布，第二个增量为第一个经 \(V'_tV_t^{-1}\) 共轭所得。记这对增量的条件 Fourier 矩阵为 \(M_t\)，则 \(\hat P_I=M_1\cdots M_b\)。

写 \(D_l^{(j)}=d\pi_j(e_l)\)，\(u=\exp(-\Lambda d/2)\)。由中心对称、(S4) 及表示的 Casimir 恒等式，
\[
 \begin{split}
 M_t-u I
 &=\tfrac12 \Lambda d\delta_t I+
 d(1-\delta_t)\sum_{l,v=1}^3(G_t)_{vl}
               D_l^{(j)}\otimes D_v^{(k)}+E_t,\\
 \|E_t\|&\le C J^4d^2,\qquad
 \|M_t-I\|+|1-u|\le C J^2d .                                    \tag{S14}
 \end{split}
\]
确实同时用同一李代数角 \(\theta_t n_t\)，第二个分量旋转为 \(\theta_tG_t n_t\)。把酉指数按两种相反方向平均，二次项中两只平方给 \(-\Lambda d(1-\delta_t)I/2\)，两只交项等量。由 \(||X_t|^2-\theta_t^2|\le C|X_t|^4\) 及四次余项得上界。最后一项只展开到一次，余项按二次付费。各矩阵范均取算子范，估计对所有 \(j,k\) 有效。

给 \(\mathcal B\) 后，对于 \(t>s\)，再给第 \(s\) 个时标前的预留键，\(G_t\) 的条件期望范至多
\[
      (1+8/(6\beta))^{-(t-s)}.
\]
这是两段新鲜原线各用伴随表示的 [#288 D1](../physical-tube288/Density.md)，每段至少 \(t-s\) 步。故对每个矩阵元和 \(l\le b\)，
\[
 \left\|\sum_{t\le l}(1-\delta_t)(G_t)_{vw}
      \right\|_{L^2(\mathcal B)}\le C\sqrt{\beta l}.                \tag{S15}
\]
此处及下文 \(\|Y\|_{L^2(\mathcal B)}=(E[|Y|^2\mid\mathcal B])^{1/2}\)。直接展开平方，对非对角项求几何和。权重 \(1-\delta_t\) 已由 \(\mathcal B\) 确定。

按原序望远镜，把 (S14) 的每个交项夹在 \(M_1\cdots M_{t-1}\) 与 \(u^{b-t}\) 间。扣除标量 \(d(1-\delta_t)(G_t)_{vl}\)，余下矩阵记 \(T_t\)，则 \(\|T_b\|\le C J^2,\ \|T_{t+1}-T_t\|\le C J^4d\)。以 (S15) 对标量作一次分部求和，费用至多 \(C d\sqrt{\beta b}(J^2+bdJ^4)\)。连同纯量偏差、四次余项，若 \(bd\ge a>0\)，得
\[
 \left\|\|\hat P_I-u^b I\|_{\rm op}\right\|_{L^2(\mathcal B)}
 \le C_{a,T} J^4\left(\bar\delta_I+\sqrt{\beta/b}\right),
 \qquad \bar\delta_I=b^{-1}\sum_{t\in I}\delta_t .                \tag{S16}
\]
此估计没有令 \(G_t\) 和以前的 \(M_s\) 相互独立。

## 5　分段反演，保留低频速度

取 \(N=r+12\)。当 \(\bar\delta\le1/16\)，将全部合格时标 \(\delta_t\le1/4\) 按顺序均分成 \(N\) 组，数量相差至多一，以此切成连续的 \(N\) 段，包含全部空档及未合格层。记第 \(\nu\) 段为 \(I_\nu\)，合格表为 \(G_\nu\)，大小 \(g_\nu\)，实测层数 \(b_\nu\)。当 \(q\ge C_r\beta\) 时有 \(g_\nu\ge q/(2N)\ge C_*\beta\)，\(g_\nu d\ge\tau_0/(2N)\)，\(\bar\delta_{I_\nu}\le2N\bar\delta\)。切分只依赖 \(\mathcal B\)。

(S3) 先在每段末端右除本段预留线，再分别按两条线在段首之前的**裸前缀**共轭，按序相乘即得整段。因给 \(\mathcal O\) 时各段所用选键独立，
\[
 \hat P=\prod_{\nu=1}^N U_\nu\,\hat P_{I_\nu}U_\nu^* ,             \tag{S17}
\]
其中 \(U_\nu\) 是两只裸前缀的表示张量积。它们可能依赖此前整段，算子范和距纯量矩阵的算子范却不受共轭影响。给 \(\mathcal B\) 时，\(\hat P_{I_\nu}\) 仅依赖第 \(\nu\) 段内两条预留线，因而不同段的这些范数独立。

用 (S17) 与 \(\prod_\nu u^{b_\nu}I\) 作望远镜。在每一项中，差因子用 (S16)，其余 \(N-1\) 个因子各用一次 (S5) 或 \(u^{b_\nu}\le C_{\tau_0,N} J^{-1}\)。独立性给
\[
 \left\|\|\hat P-e^{-\Lambda\tau/2}I\|_{\rm op}\right\|_{L^2(\mathcal B)}
  \le C_{r,\tau_0,T}\,J^{5-N}
                    (\bar\delta+\sqrt{\beta/q}).                 \tag{S18}
\]
在双群 Peter–Weyl 反演中，至多 \(r\) 次单位不变导数的每个 \((j,k)\) 项费用至多
\((j+1)^2(k+1)^2J^r\) 乘系数的算子范。用 \(j+k=J-1\) 的 \(J\) 对求和，(S18) 剩下 \(\sum_{J\ge1}J^{r+10-N}=\sum_{J\ge1}J^{-2}\)。由三角不等式，反演及其这些导数都几乎处处绝对一致收敛，反演给出原条件律的密度并满足 (S1)。这里 \(C^r\) 可用六个固定单位不变方向的所有至多 \(r\) 阶乘积定义。

## 6　异常钉值与未筛选平均

只取平均 TV 可略去本节。为了证明密度版本 (S2)，对 \(\bar\delta>1/16\) 的 \(\mathcal B\)，改将全部实测层均分为 \(N\) 段，表 \(G_\nu\) 取整段实测层。在 (S13) 保留 \(\mathcal H_{I_\nu}\)。按 (S17) 直接相乘并反演，
\[
 E[\|p_{\mathcal O}\|_{C^r}^2\mid\mathcal B]
   \le C_{r,\tau_0,T}\prod_{\nu=1}^N\mathcal H_{I_\nu}^{1/2}.      \tag{S19}
\]
此时各段的总衰减是 \(J^{-N}\)。以下控制右端。对每个实测层预置一个所选点 \(e_t\)，令 \(\sigma_t=|S_{e_t}|\) 为其 [#298 (2)](Charge.md) 六钉平均模长。球面平均 \(\int |y+r\omega|^{-1}d\nu(\omega)=1/\max(|y|,r)\) 和单键角积分给
\[
 E[|X_t|^{-1}\mid\mathcal B]\le m E[|F_{e_t}|^{-1}\mid\mathcal B]
   \le C m\sqrt\beta/\sigma_t,\qquad
 L_t\le C\sqrt m/\sigma_t .                                      \tag{S20}
\]
确实参数 \(6\beta\sigma_t\) 的单键角密度正比于 \(\sin^2\theta\,e^{-6\beta\sigma_t(1-\cos\theta)}\)，乘 \(1/\sin\theta\) 后的均值至多 \(C\sqrt{1+6\beta\sigma_t}\)。

对任意不同的实测层 \(t_1,\ldots,t_p\)，有
\[
             E\prod_{i=1}^p \sigma_{t_i}^{-1}
                 \le (C\beta^{3/2})^p .                           \tag{S21}
\]
在每层取 \(e_t\) 正第一空间方向邻点的时间键。它在 \(\mathcal B\) 内，且只出现在该层这六钉中的一条。所挑的这些邻点键分属不同时间层，因而互不共面，也不会出现在其它被测时层的六钉里。在**全原律上**给除这些邻点键外的所有键，则它们独立，各密度相对 Haar 至多 \(C\beta^{3/2}\)，由同一单键角积分的分母下端得到。此时 \(6\sigma_t=|x+y|\)，\(x\) 是该邻点键左右乘已知单位元，\(y\) 固定。这次条件化时已不保留异常事件的指标。

单位三球概率 Haar 有精确积分
\[
 \int |x+y|^{-2}dx
   =\frac{2}{\pi}\int_0^\pi\frac{\sin^2\theta}{1-2u\cos\theta+u^2}\,d\theta
   =\frac1{\max(1,u)^2},\qquad u=|y|.
\]
在 \(u<1\) 用分母倒数的展开 \((1+2\sum_{n\ge1}u^n\cos(n\theta))/(1-u^2)\)，仅零、二阶留下。\(u=1\) 直接约去半角正弦平方，\(u>1\) 提出 \(u^2\)。Cauchy 给一次倒数积分至多一。逐个条件积分得到 (S21)，左端各 \(\sigma_{t_i}^{-1}\) 同时换为 \(\sigma_{t_i}^{-2}\) 也成立，常数增大。这也排除了固定点零钉有正概率。

把异常情形使用的均分表在所有场上固定下来。展开 \(\prod_\nu\mathcal H_{I_\nu}\)，每个乘积最多有 \(KN\) 个互不重复的时标，表的计数已由各 \(g_\nu^{-K}\) 支付。因此
\[
       E\prod_\nu\mathcal H_{I_\nu}
              \le C_N(1+\sqrt m\,\beta^{3/2})^{KN}.                \tag{S22}
\]
由 [#298 (8)](Charge.md) 取 \(u=qm\)，当 \(\beta\ge\beta_0\) 时 \(\Pr(\bar\delta>1/16)\le e^{-qm}\)。将 (S19) 乘此事件的指标再用 Cauchy 和 (S22)，得到 \(C_{r,\tau_0,T}e^{-cqm}\)，这里 \(q\ge C_r\beta\)。其余场上用 (S1) 和 \(E\bar\delta^2\le C\beta^{-2}\)，后者由 [#288 L1](../physical-tube288/Local.md) 的单面四次矩及条件 Jensen 给出。合并得到 (S2)。

## 7　条件热时间、反向熵和共线检验

若目标也可读 \(\mathcal B\)，令 \(\tau_*=d\sum_t(1-\delta_t)\)。在 (S1) 适用的每份 \(\mathcal B\) 上可加强为
\[
 E[\|p_{\mathcal O}-K_{\tau_*}\|_{C^r}^2\mid\mathcal B]
       \le C_{r,\tau_0,T}\,\beta/q.                              \tag{S23}
\]
在 (S14) 逐层改用 \(u_t=\exp[-\Lambda d(1-\delta_t)/2]\)，纯量偏差消失。分部求和中 \(u^{b-t}\) 改成后段的 \(\prod_{v>t}u_v\)，同一差分上界成立。各段的校准时间至少 \(3g_\nu d/4\)，反演仍如 (S18)。在预留键上不做任何偏差调整。

**不能去掉 \(\beta\to\infty\)。** 只假设 \(q/\beta\to\infty,\ \tau\in[\tau_0,T]\) 不够。例如固定 \(\beta=1\)，取 \(q=6m\to\infty\)。令 \(a(b)\) 为密度正比于 \(e^{b\Re x}\) 的单键实部均值。其导数是实部方差，故 \(c_e=|S_e|a(6\beta|S_e|)\le a(6\beta)<1\)。因 \((1+x)^{-1/2}\ge1-x/2\)，给每份 \(\mathcal O\) 都有
\[
 E[\Re Z\mid\mathcal O]=\prod_t E[\cos\theta_t\mid\mathcal O]
       \ge (1-3d\,a(6\beta)/2)^q.                               \tag{S24}
\]
例中右端趋于 \(e^{-3a(6)/2}>e^{-3/2}\)。第一条边缘已否证以 \(\tau\) 为时钟的结论。两个误差项在真实 Wilson 几何中的下界见 [速度检验](Sharp.md)。

**反向熵。** 在任意固定有限格、任一 \(\mathcal B\) 下，预留键的单键密度处处严格正。可逐步取两条带接头的线相等，因而对任意 \(0<\epsilon<1\)，记录事件
\[
       \max_t {\rm dist}(V'_t V_t^{-1},1)<\epsilon/(2q)
\]
有正条件概率。这里 \(V_t,V'_t\) 都从整段起点算。距离双不变，每层两个共轭增量相距至多 \(\epsilon/q\)，故给此记录时 \({\rm dist}(Z,Z')\le\epsilon\) 逐场成立。\(K_\tau\) 在该带外有正质量。因此 \(E D(K_\tau\Vert\mathcal L(F\mid\mathcal O))=+\infty\)，即使先给合格的 \(\mathcal B\) 亦然。令 \(\epsilon\downarrow0\) 又知给记录的 TV 本质上确界为一。若两路强制共用同一条预留线且接头相同，则 \(Z=Z'\) 逐场成立，条件 TV 恒为一。

**物理反查。** 本试验测得的是给原记录后的有序插入方向。它允许任意 \(\mathcal O\) 可测的有界权，不能据此把完整空间片上的信息或未测空档的能量相关替换成独立热核。原多项式的两只模长在本题中逐场相同。取单位方向避免将模长的一致性误算为可分离的连续随机量。

1. \(U(1)^3\) 及三色自由 Maxwell 的原带电读法下，共轭不改变每层插入，两条校正后方向逐场相同。把三色高斯量送进非交换矩阵会改变试验。自由纵模 \(E=2\pi/x\) 在方盒 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y\) 延长 \(x\) 则 \(YE\to0\)。本题的时间由实际点数校准，不能排除这一无隙机制。
2. Banks–Zaks 和热边界 \(\mathcal N=4\) 容许非交换短距读数。有物质时要重新证明无共面条件独立及单键界，此处没有推出或排除红外共形。
3. 固定 \(Z_c=1/T_c\) 的三维 Ising 型临界检验要保持该短周期再放大其余方向。整缝乘中心时各层面力与所用前缀的伴随旋转不变。即便给全部空间片和两条预留线后联合读数趋于独立热核，原片仍可有临界慢信息。没有由此推出普通 S1、单尺度 32 或指定相的质量隙。

## 8　有限复算

在本目录运行下列命令，依赖 NumPy，只读，见[脚本](smooth.py)。

~~~sh
python3 -IB smooth.py
~~~

在 \(8\times4^3\) 周期格用固定种子的任意单位四元数边值，真实读取六钉、空间接头和两条预留线，检查两条方向的规范共轭、十四个分段及二十八只短边矩形的代数。对全部二十四根球面导数作中心差分，核对 (S6)、(S11)，并将两线设为同线检查秩从六降到三。另用三只球面各六个带符号轴，精确积分 (S9) 的线性试验向量场所生二次多项式，核对交换子符号和等式。对 (S21) 另作单球角积分。再用带符号轴及二进旋转枚举检查 (R5)、(R6)、(R9)。仅作代数及微分核查。没有用这些边值作 Wilson 样本或验证极限。
