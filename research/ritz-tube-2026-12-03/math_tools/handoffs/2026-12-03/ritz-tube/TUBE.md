# 由正起点接触回到局部条件方差

固定[主控第 28 轮的格距、原面与提取次序](../unfolded-cone/README.md)。普通四维各向同性 SU(2)，有限 \(\beta\ge2\)。偶空间周期先取时间真空，再扩三个空间轴，任一所得局域聚点。使用[整片 Markov、时间规和局部 DLR](../corner-team/seed19-sources.md)。下文 D 始终是正整数格步。所有局部运算先固定 D。新试词含过去一片与时间键。只读时零空间的另一方案见 [SPATIAL](SPATIAL.md)。

## 1　有界误差的条件积分

设实规范不变多项式 g 只读第零片有限空间边集 S。令 \(S^0=S\)，\(S^{j+1}\) 加入在同一磁面上碰 \(S^j\) 的所有空间边。时间管放开
\[
   \mathcal T_D=\{(i,e):0\le i<D,\ e\in S^{D-1-i}\}.
\]
记 \(\mathcal O_D\) 为管外全部原场，含全部时间键、全部过去至 −1 和全部未来从 D 起。给定时间键，转时间规时这是同一个条件域。对每个 \(\epsilon>0\)，可由 g、D、\(\beta,\epsilon\) 预制一把只读第 −1、0 片和两片间时间键的有界多项式 G，使
\[
     \|E[G\mid\mathcal O_D]-g(X_D)\|_\infty\le\epsilon,\qquad
     \|G\|_\infty\le C_D<\infty .                                         \tag{1}
\]
这是一项局部条件积分估计。高阶精确反转移可能不存在，见 [seed21-proof](../corner-team/seed21-proof.md) 的单面负矩。这里 \(C_D\) 可以随精度要求发散。

**构造。** 从 \(f_0=g(X_0)\) 出发。第 r 步将 \(f_{r-1}(X_{-1},X_0)\) 前移一格，固定第零片 \(S^{r-1}\) 外部及其余时间片。写 x 为第零片此边组、y 为第 1 片同组，s 为组内边数。前移后的多项式为 \(f(x,y)\)，其余参数留在零片。x 的条件密度是
\[
  Z(y)^{-1}e^{\Phi(x)}K(x,y),\qquad K(x,y)=e^{\beta\sum x_e\cdot y_e}.
\]
\(\Phi\) 包含碰这组边的全部磁面和到 −1 片的电项，每个面只计一次。有 \(|\Phi|\le5bs,\ |\Phi+\log K|\le6bs\)，此节 \(b=\lceil\beta\rceil\)。令 \(E_j\) 为指数的 j 次 Taylor 多项式。取
\[
 T_N(y)=\int E_N(\Phi+\log K)f(x,y)\,dx,\quad
 B_N(x)=K^{-1}T_N(x),\quad f_r=E_M(-\Phi)B_N.
\]
积分相对于乘积概率 Haar，只在有限次球谐上求逆。K 在每根边 l 次空间的乘子是 \(2I_{l+1}(\beta)/\beta\)，大于等于 \(1/(l+1)!\)。若输入次数至多 p、模至多 A，令 \(L=p+N\)，则
\[
 \|B_N\|_\infty\le A\,3^{6bs}(L+1)^{2s}(L+1)!,
 \quad C=A\,3^{11bs}(L+1)^{2s}(L+1)! .
\]
因为 y 总次数至多 L，\(\prod(l_e+1)!\le(L+1)!\)，乘积球谐维数平方根至多 \((L+1)^{2s}\)，最后一步用加法公式。故 \(\|f_r\|_\infty\le C\)，新总次数可取 \(p+4N+4M\)。多项式只读中央 \(S^r\) 和前片 \(S^{r-1}\)。逐步先选 N，再选 M，使
\[
 A3^{12bs}\frac{(6bs)^{N+1}}{(N+1)!}\le\epsilon/(2D),\qquad
 C\frac{(5bs)^{M+1}}{(M+1)!}\le\epsilon/(2D).
\]
第一项包含除以 \(Z(y)\ge3^{-6bs}\) 的成本。第二项在条件平均之前已是一致误差。因 \(\int K(x,y)B_N(x)\,dx=T_N(y)\)，每步
\(\|E[f_r-\tau f_{r-1}\mid (X_0^{S^{r-1}})^{\rm ext}]\|_\infty\le\epsilon/D\)。
这里 ext 保留除所列边以外的一切。积分核与 Haar 对同时空间规变协变，球谐逆与之对易。把前片链接用时间键平行移动到零片即可恢复原场读法。

**误差没有被下一步的逆算子放大。** 在原路径上写
\[
             f_D-\tau^Dg=\sum_{r=1}^D\tau^{D-r}(f_r-\tau f_{r-1}).
\]
第 r 项中心在 \(D-r\)，恰放开 \(S^{r-1}\)。共同管外域在每个单步外域内，取条件均值后逐项相加得 (1)，\(G=f_D\)。这也解释了为何把全部步的旧信息固定成单个零片外部会出错。D=1 还可按 [seed21 式 (6)](../corner-team/seed21-proof.md) 取有界精确的非多项式 G。

## 2　把同一份响应计入时间损失

令 u 为时零物理态，\(w=P^D u\)，\(Z_D=G-E[G\mid\mathcal O_D]\)。有
\[
 \begin{split}
 \langle Z_D,w(X_0)\rangle
   &=E\{\overline{E[G\mid\mathcal O_D]}\,[u(X_D)-w(X_0)]\},\\
 |\langle Z_D,w\rangle-\langle g,(1-P^{2D})u\rangle|
   &\le\epsilon\sqrt{\|u\|^2-\|w\|^2}.                                  \tag{2}
 \end{split}
\]
第一行用 G 只在过去及中央，故 \(E[\bar G w]=E[\bar G u(X_D)]\)。随后用 \(u(X_D)\) 对管外可测。第二行中 \(E[\bar g(X_D)w(X_0)]=\langle g,P^{2D}u\rangle\)，扣除项的符号和时距都不可改。G 在时间规下的原场表达只需前臂，不要求 w 或 u 在空间局域。

\[
 \boxed{\quad
 \langle w,(1-P^2)w\rangle\ \ge\
 E\operatorname{Var}(w(X_0)\mid\mathcal O_D)\ \ge\
 \frac{[|\langle g,(1-P^{2D})u\rangle|-
 \epsilon\sqrt{\|u\|^2-\|w\|^2}]_+^2}{C_D^2}.\quad}                     \tag{3}
\]
前一片已在管外，第一步用嵌套条件方差。第二步是同一个 \(Z_D\) 的 Cauchy，成本也可直接用
\(E|G|^2-[\|g\|-\epsilon]_+^2\)，若分母为零则不取商。对 \(1-P\) 付一半因子，对 \(1-P^b,b\ge2\) 不减。管外还可以缩成全部过去与零片释放区外部。不能无条件加上管内标签。

**一项独立的充分必要性表述。** 若 \(E\operatorname{Var}(P^D u\mid\mathcal O_D)=0\)，则对支架在 S 的每个 g，\(\langle g,(1-P^{2D})u\rangle=0\)，由 (2) 对每个精度分别取证即可。这里不主张固定 S 下的反向。若对所有有限 S 都为零且 u 属于时零物理空间，则局域规范不变多项式稠密，故 \(Pu=u\)。反向由 (3) 左端得零。这里没有对 \(P^{-D}g\) 取无穷精度极限。

## 3　正起点，原双磁面与同一条最慢本征线

令 \(v_h=(U^h-U^{-h})F,\ u=q(P^a)v_h\)，表为 \(D,D+a,\ldots,D+da\)，q 是任一 \(P^b\) 压缩的首一实 Ritz 多项式，\(n=d+1\)。沿用 [RITZ](../unfolded-cone/RITZ.md) 的 \(K=c^2\rho^{4an}/a,\ \alpha=3K/4\)。[复核稿](AUDIT.md) 证明即使 D 正，仍有 \(|q(0)|\ge K,\ |q(0)|/|q|_2\ge\alpha\)，与真正未移位的首系数分开。置 \(B_0=\sqrt2 A_0/\beta\)，根在 \((0,1)\) 给 \(\|u\|\le B_0\)。

只在正侧放一把[双磁面](../corner-team/seed28-explore.md)试词
\[
 g=(-1)^d U^h(1-V)Q_m(V)Y,\qquad
 m^2\ge 60M_F M_Y/(\delta\alpha),\quad m\ge1.
\]
将原式 (8) 用于 \((1-s^{2D})q(s^a)\)。虚拟误差至多 \(20\sqrt2 M_F M_Y |q|_2/m^2\)，真实零距仅在 \(x=+h\) 的第一张面上产生 \(\mathcal N(Y,F)(-1)^dq(0)\ge\delta|q(0)|\)。取 \(\epsilon=\delta K/(4B_0)\)。则 (2) 的实部至少 \(\delta K/4\)，同一 G 和 \(Z_D\) 在每一条单独本征线上都给
\[
 \frac{E\operatorname{Var}(w\mid\mathcal O_D)}{\|w\|^2}
          \ge \left(\frac{\delta K}{4 B_0 C_D}\right)^2.                \tag{4}
\]
固定 a、h、d、D、\(\beta\) 时，不用先求解时间矩阵，不必指定 b，代价可能极大。若 \(h\ge D\)，管内所有空间边的 x 端点至少为 1，旧信息可读完整负 x 半墙、过去和管外未来。若 \(h<D\) 只保证所列管外域。这里使用的是正侧单词，不能减半后再照领正负合词的接触系数二。

## 4　固定整表的同一释放域

取任意 \(1\le T_1<\cdots<T_k\)，\(W_j=P^{T_j}v_h\)。第 i 行按前节取 D 为 \(T_i\)，不加符号，单列输入 \(u=P^{T_j-T_i}v_h\) 用于 \(j\ge i\)。令 \(Z_i\) 按各自外域中心化，最后取管并的外域 \(\mathcal O\)。每个 \(Z_i\) 与 \(\mathcal O\) 正交。写 \(R_{ij}=\langle Z_i,W_j\rangle,\ \mathcal N=\mathcal N(Y,F)\ge\delta\)。由 (2) 和原式 (8)，
\[
 |R_{ij}-\mathcal N1_{i=j}|\le 20 M_FM_Y/m_i^2+\epsilon_i B_0\quad(j\ge i),
 \qquad |R_{ij}|\le C_i B_0\quad(j<i).
\]
第一式中两时间相差 \(2T_i>0\)，x 与时间模板的总二范数正好是 2。后一式保留所有大交叉。

令 \(s_k=1\)，从末行往前选。已知 \(s_i\ge1\)，使第一式右端至多 \(\delta/(4ks_i)\)，再算该行 (1) 的 \(C_i\)。若 \(i>1\)，取 \(s_{i-1}=s_i\max(1,4k C_iB_0/\delta)\)。于是对 \(S_0=\operatorname{diag}(s_i)\)，\(S_0RS_0^{-1}-\mathcal N I\) 各元素绝对值至多 \(\delta/(4k)\)，故 \(\sigma_{\min}(R)\ge3\delta/(4s_1)\)。试词 Gram \(J=Z^*Z\preceq[\sum_i C_i^2]I\) 且严格正。因此
\[
 W^*(1-P^2)W\succeq E\operatorname{Cov}(W\mid\mathcal O)
 \succeq R^*J^{-1}R\succeq
 \frac{9\delta^2}{16s_1^2\sum_i C_i^2}I
 \succeq\frac{9\delta^2}{16s_1^2kB_0^2\sum_i C_i^2}\,W^*W .             \tag{5}
\]
选择相同 m 再忽略下三角没有这项保证。若 \(h\ge T_k\)，整个旧负半墙仍可保留。含零起点的表可先把各列前推一格，再用 \(P^2(1-P^2)\preceq1-P^2\) 及上式绝对下端传回时间损失，不能据此声称原零起点同域的条件方差下端。整张表的时间收缩此前由不同方法得到。这里新增的是原管外条件方差和明确试词。

## 5　怎样读取同一态

直接配对 \(E[\bar G_i W_j]\) 可用真实未来 \(v_h(X_{T_j})\)。减去的 \(E[\bar g_i(X_{T_i})W_j]\) 要在中央反射一臂，等于时间和 \(T_i+T_j\) 的二点。若在同一前臂读两次会换成时间差。对所有 j 都有
\[
 |R_{ij}-(E[\bar G_i v_h(X_{T_j})]-E[\bar g_i(X_{-T_i})v_h(X_{T_j})])|
 \le \epsilon_i \|W_j\|.
\]

**统一到可由原配对读出的完整成本。** 令 \(D_i'=G_i-g_i(X_{T_i})\)，记 \(J'=E[D'^*D']\) 为这组原路径变量的完整 Gram，\(R'\) 为上式括号内的真实交叉矩阵。即使某个 \(X_{T_i}\) 不在共同外域，仍有 \(\|E[D'_i\mid\mathcal O]\|_\infty\le\epsilon_i\)，因为 \(\mathcal O\subset\mathcal O_i\)。对任意已选实系数矩阵 L、\(t>0\)，置 \(E_0=(\sum_i\epsilon_i^2)I,\ A=W^*W\)，得
\[
 E\operatorname{Cov}(W\mid\mathcal O)\succeq
 R'^*L+L^*R'-L^*J'L-tA-t^{-1}L^*E_0L.                                  \tag{6}
\]
在同一外域内将 D' 各列中心化，成本只减，交叉误差以 Cauchy 和 Young 上控即得。此处 \(J'\) 内的两个未来端点按同一原路径读取，\(R'\) 的减项用对臂。不能把各行按不同外域中心化后的 Gram 直接视作 \(G^*G\) 的压缩。积分或统计只需一张固定 L 的齐次行，拟合后须另付验证。对零残差，取 \(t\downarrow0\)。[八态有理复算](tube.py)核对两种中心化和非零误差。未给生产圆和原真空的差额、有效起始尺寸或随时间表增长的共同下端。
