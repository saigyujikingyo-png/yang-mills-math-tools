# 第 134 轮　普通半圆单弧换接的有限余量与可见热根

2026-12-16。承接 12 月 15 日系列。先给一条不读热标签、不需要同史的**有限格恒等式**。再回到 [CL1](math_tools/handoffs/2026-12-15/physical-cold130/README.md) 的发散分支，分清普通短圆上能看见的正指数与集中到单片稀有集上的正指数。有限式用真实对径切口，极限式允许不等长弧。

* 两份独立普通 \(R\) 圆上各取一条半弧，交叉接其末端。记所换半弧的未归一核比为 \(r\)，\(c_R=\log(K_R/K_{2R})\)，\(K_R\) 为真空归一全迹。则
  \[
    {K_R\over2} E\sqrt r(1-\sqrt r)^2\ \le\ 1-e^{-c_R}.          \tag{SU1}
  \]
  当 \(c_R\to0,\ K_R\to\infty\)，典型的 \(-\log r-2\log K_R\) 必须趋于 \(+\infty\)，有显式概率界。即便没有公共标签也成立。
* [CP2](math_tools/handoffs/2026-12-15/physical-compression129/README.md) 下，记 \(g_R\) 为单张原片概率密度的平方根，\(W_s\) 用共同四体积减法，\(Z_R=\operatorname{Tr}W_R\)。任一固定 \(0<s<R\) 的单弧比记作 \(r_s\)。有
  \[
   Z_R E\sqrt{r_s}=\langle g_R,W_sg_R\rangle+o(1),\qquad
   Z_R E[\sqrt{r_s}\,;\ r_s\le1/4]
           =\langle g_R,W_sg_R\rangle-1+o(1).                    \tag{SU2}
  \]
  没有假设高态在单片上绝对连续地留存，即无需 CL23。后一个量在允许的极限中恰好量出**普通根能看见的额外幅度**。用 \(h\) 或 \(X_n\) 代 \(Z_R\) 仍成立。
* 若这份额外幅度在一个固定正时距沿子列趋零，该子列任意固定正指数窗内的**全部谱态**必同时集中到同一单片稀有集。反之，若信号保持正下端，仅靠普通两圆，以固定正概率就能看见 \(r_s\) 落在 \(h^{-2}\) 的两个常数倍之间。见 §§4–5。两种情形都有严格正的连续半群例。

## 1　两份真圆，三个非负量

取同一空间上的普通实对称转移，\(T_v\) 按首根归一，\(K_v=\operatorname{Tr}T_v\)，格步上 \(T_{v+w}=T_vT_w\)。正时核逐点严格正，取整片积 Haar。所有弧留端片半磁权。两份独立真圆的两个端点分别记作 \((x_i,y_i)\)，密度为
\[
  {T_s(x_i,y_i)T_{R-s}(x_i,y_i)\over K_R},\qquad
  r_s={T_s(x_1,y_2)T_s(x_2,y_1)\over T_s(x_1,y_1)T_s(x_2,y_2)} .
\]
只把这一弧的末端互换。其余原边可按条件积分。配分因子、共同体积减法和端片对称因子在这个比中全部消去。给 \(g_R(x)^2=T_R(x,x)/K_R\)，[RA18](math_tools/handoffs/2026-12-15/physical-radial133/README.md) 给
\[
 E r_s=K_{2R}/K_R^2,\qquad
 K_R E\sqrt{r_s}\le\langle g_R,T_Rg_R\rangle\le1.                \tag{SU3}
\]
第一式为拼成一条两倍圆。第二式把四根的两个几何平均各换成算术平均，再沿剩下的路径积分。

现在 \(s=R/2\) 恰为格步，\(r=r_s\)。交换 \(y_1,y_2\) 后，\(r\) 变成倒数，**原律**的密度比为 \(r^2\)。所以对任意非负 \(F\)，
\[
   E F(r)=E[r^2 F(1/r)],\qquad E r^{3/2}=E\sqrt r .
\]
由此得到三项均非负的精确分解
\[
\boxed{\begin{aligned}
 1-e^{-c_R}
 &=\big[1-\langle g_R,T_Rg_R\rangle\big]\\
 &\quad+\big[\langle g_R,T_Rg_R\rangle-K_R E\sqrt r\big]\\
 &\quad+{K_R\over2}E[\sqrt r(1-\sqrt r)^2].
\end{aligned}}                                                    \tag{SU4}
\]
接近 \(r=1\) 的碰撞可能主导 \(E r\)，却不会给末项等量贡献。对任意 \(0<\eta<1,\ z>0\)，
\[
 \Pr\{K_R\sqrt r\ge z\}\le {2(1-e^{-c_R})\over(1-\eta)^2z}
                                  +{e^{-c_R}\over \eta^2 K_R}.   \tag{SU5}
\]
分别在 \(\sqrt r\le\eta\) 用 SU4 和在其外用 SU3。故 \(c_R\to0\) 且 \(K_R\to\infty\) 时 \(K_R\sqrt r\to0\) 依概率成立。若 \(c_R>0\)，还有 \(K_R\sqrt r=O_{\Pr}(c_R)\) 沿该列成立。用 \(E\sqrt r\) 直接作 Markov 只给 \(O_{\Pr}(1)\)。

有一个对真实运输有用的版本。任何非负读数 \(U\) 若给四端后 \(E[U\mid x_1,x_2,y_1,y_2]\le r\)，则
\[
 \Pr\{K_R\sqrt U\ge z\}
      \le {2(1-e^{-c_R})\over(1-\eta)^2 z}
                                      +{e^{-c_R}\over\eta^2K_R}. \tag{SU6}
\]
给四端先用条件 Markov 得 \(\min(1,K_R^2r/z^2)\le K_R\sqrt r/z\)。可取含 Jacobian 的换接权或 RA20 的条件切换票。用 \(U\) 代替 \(r\) 写 SU4 一般不对。两臂长度不等时交换末端的密度比为 \(r_s r_{R-s}\)，也不能照搬 SU4。

## 2　同一物理历史上的换接比

以下只在 [CP2](math_tools/handoffs/2026-12-15/physical-compression129/README.md) 的条件下用。四维基本 \(SU(2)\)，普通 Wilson 全 Gauss，真实正时间和整片观察，同一原历史、共同四体积减法及 [S1 全尾](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)。用 \(u_n=2^nu_0\) 为长度，固定三条空间边和每个所需正时长。先在每个有限前缀选相容的实际格步，沿原历史加细、扩原外盒，最后沿 \(h=h_n=X_n+O(1)\to\infty\) 取列。可在正余量内做整格逼近。固定任意小的正时长，按该顺序取完极限才令它趋零。没有使用分数次矩阵幂的逐点正性。

沿所选时间轴，\(W_v\) 的非零本征值为 \(e^{v\lambda_i}\)，\(c=\max\lambda_i\)，\(T_v=e^{-cv}W_v\)，\(Z_v=\operatorname{Tr}W_v=e^{cv}K_v\)。有
\[
  |Z_v-h|+\|W_v\|_{\rm op}+\sum_i\lambda_i^2 e^{v\lambda_i}=O_v(1),
  \qquad c_R=cR+O_R(h^{-1}).                                     \tag{SU7}
\]
最后一式沿同一空间取 \(R,2R\) 的迹比。特别若在该形状 \(c\to0\)，SU5–6 给出的典型损失比 \(2\log h\) 多发散一项。没有把某一空间截面的 \(c\) 平移到另一形状。

记 \(g=g_R,\ \mu=g^2dx\)。分母改成
\[
 A_v(x,y)=W_v(x,y)/(g(x)g(y)),\quad A=A_s,\quad B=A_{R-s},\quad
 P={AB\over Z_R}\mu^{\otimes2},
\]
其中定义 \(P\) 时 \(AB\) 是逐点乘法。算子按 \(\mu\) 积分，与原 \(W_v\) 等距。\(P\) 为一份真圆的端对，边缘都是 \(\mu\)。在 [CL14、CL21、CL32](math_tools/handoffs/2026-12-15/physical-cold130/README.md) 取 \(2r_{\rm CL}=R\)，用同一片分割 \(J(x)\)，各类 \(p_i=\mu\{J=i\}\)，类内条件律 \(\mu_i\)。星类质量 \(o(1)\)，其余类一致有 \(hp_i=1+o(1)\)。写
\[
 M=\sum p_i\mu_i^{\otimes2},\qquad
 \bar A_v(x,y)=a_v(J(x),J(y))=E_{\mu_{J(x)}\otimes\mu_{J(y)}}A_v .
\]
零质量类略去。两实变量的同号非星集记为 \(\mathcal D\)。上述结果给
\[
 \begin{aligned}
 \|P-M\|_1 +\|A_v^2\mu^{\otimes2}/Z_{2v}-M\|_1&=o(1),\\
 \|A_v-\bar A_v\|_{L^1(\mu^{\otimes2})}&=o(1),\\
 \int_{\mathcal D}|A_v-1/p_{J(x)}|\,d\mu^{\otimes2}
  +\int_{\mathcal D}|\bar A_v-1/p_{J(x)}|\,d\mu^{\otimes2}&=o(1).
 \end{aligned}                                                    \tag{SU8}
\]
这里 \(v>0\) 固定，\(P\) 的弧长不必对径。首行可先用 CL14 的 Hilbert–Schmidt 比较把 \(W_s W_{R-s}/Z_R\) 换成 \(W_{R/2}^2/Z_R\)，再用 CL21。末行对首行中的平方密度开根，在 \(\mathcal D\) 上用 \(\mu^{\otimes2}(\mathcal D)\sim 1/h\) 和 Cauchy，再按块平均。两算子 \(A_v,\bar A_v\) 的范数均至多 \(e^{cv}\)。由此
\[
 m(v):=\langle g,W_vg\rangle=\iint A_v\,d\mu^{\otimes2}
                 \in[1-o(1),e^{cv}].                            \tag{SU9}
\]

## 3　从四端比值到单片两两配对

以下逼近取一范，包含稀有碰撞的全部质量。令 \(Y=Z_R\sqrt{r_s}\)，两个独立端对按 \(P^{\otimes2}\) 取，则
\[
 \boxed{\qquad E |Y-\bar A_s(x_1,x_2)|=o(1).\qquad}               \tag{SU10}
\]
特别，右边只读各自的起片。这里逼近的是两只真圆上已经积分了带内原边的核比。对某个随机无偏估计器，开根后不保证 SU10。

**去掉分母。** 在一份端对上写 \(t=(Z_R/A)^{1/2}\)。由 SU8，\(A/h\to1\) 在 \(M\) 下依概率成立，故在 \(P\) 下也成立。又 \(E_Pt^2=\int B\,d\mu^{\otimes2}=O(1)\)，所以 \(E_P|t-1|=o(1)\)。令 \(\nu=tP\)，每一端的边缘为 \(u\mu\)。有
\[
 \|u-1\|_1=o(1),\qquad u^2\le B\mathbf1,\qquad
 \|B\mathbf1\|_2=O(1),\qquad \|u-1\|_2=o(1).                     \tag{SU11}
\]
中间不等式是给单端的 Jensen，末式由四次矩上端和一范收敛。记 \(v(x)=E_P[|t-1|\mid x]\)，由 \(v\le u+1\) 同样有 \(\|v\|_2=o(1)\)。

**两条交叉项。** 精确地
\[
   Y\,dP^{\otimes2}=\sqrt{A(x_1,y_2)A(x_2,y_1)}\,d\nu^{\otimes2}.
\]
把第一条交叉的 \(A\) 换成 \(\bar A_s\)，其差的绝对值在 \(\nu^{\otimes2}\) 下积分为
\(\int u(x)|A-\bar A_s|(x,y)u(y)d\mu^{\otimes2}=o(1)\)。
证明先把两端的 \(u\) 换为一。误差由算子 \(A+\bar A_s\) 的范数和 SU11 支付，然后用 SU8。另一条相同。由 \(|\sqrt a-\sqrt b|^2\le|a-b|\) 和 Cauchy，几何平均的一范改动也为 \(o(1)\)。每条交叉的质量均为 \(O(1)\)。

在每份端对都落入 \(\mathcal D\) 时，两个块值都等于 \(\bar A_s(x_1,x_2)\)。其余端对的 \(\nu\) 质量为 \(o(1)\)，每端边缘密度被 \(u\) 控制，一范趋零故二范也趋零。以算术平均上控几何平均，任何一条跨副本的积分都由 \(\|\bar A_s\|_{\rm op}\) 乘两端边缘密度二范支付。因此可在全体改成 \(\bar A_s(x_1,x_2)\)。最后用
\[
 |t_1 t_2-1|\le |t_1-1|t_2+|t_2-1|
\]
和 \(\|\bar A_s\|_{\rm op}\|v\|_2(\|u\|_2+1)=o(1)\) 换回 \(P^{\otimes2}\)。得 SU10 和 SU2 首式。特别没有用普通配对下的 \(o(1)\) TV 去直接乘一个可能无界的比。

## 4　去掉碰撞，不询问真实标签

令 \(\mathcal I=\{(x_1,x_2)\in\mathcal D\}\)，其概率为 \((1+o(1))/h\)。由 SU8、SU10，
\[
 E[|Y/h-1|\mid\mathcal I]=o(1),\qquad
 E[Y;\mathcal I]=1+o(1),\qquad E[Y;\mathcal I^c]=m(s)-1+o(1).
                                                                    \tag{SU12}
\]
还有 \(E[Y^2;\mathcal I^c]=o(h)\)，因为 \(E Y^2=Z_{2R}=h+O(1)\)，在 \(\mathcal I\) 上以 Cauchy 下控二阶矩已经耗尽首项。

在 \(\mathcal I^c\) 上 \(Y\) 渐近一致可积。具体地，对起片独立积下的事件 \(E\subset\mathcal D^c\)，固定 \(0<b<s\)，
\[
 \int_E \bar A_s\,d\mu^{\otimes2}
  \le e^{cb}-1+o_b(1)+\|W_s-W_b\|_{\rm HS}\sqrt{\mu^{\otimes2}(E)} .
                                                                    \tag{SU13}
\]
首项来自短时 \(b\) 的同号块质量趋一，短时剩余全给 \(E\)。末项用条件平均收缩和等距变换。固定 \(b\) 时 Hilbert–Schmidt 范数由 CL14 有界。先送事件概率趋零，再送 \(b\downarrow0\)。同样适用于给起片取条件概率的随机事件。由 SU10 即得所述一致可积性。

因此可用任意固定 \(\rho\in(0,1)\) 改写 SU12
\[
  E[Y;\ r_s\le\rho]=m(s)-1+o(1),\qquad
  E[Y;\ r_s>\rho]=1+o(1).                                        \tag{SU14}
\]
在 \(\mathcal I\) 上第一项由 SU12 趋零，因为 \(Z_R/h\to1\)。在其外第二项由 SU13 趋零。这就证明 SU2。还可以先固定 \(M\)，在信号中取 \(\min(Y,M)\)，最后令 \(M\to\infty\)，对 \(m(s)-1\) 的误差也趋零，完全不需标签或截在 \(r_s\) 的某个阈值。两个可排的分支是

* 若 \(m(s)-1\to0\)，则 \(h\sqrt{r_s}\to0\) 依概率成立，\(-\log r_s-2\log h\to+\infty\) 依概率成立。
* 若 \(\liminf(m(s)-1)>0\)，则存在常数 \(0<d<D<\infty,\ p>0\)，使 \(\Pr(d\le h\sqrt{r_s}\le D)\ge p\) 对充分晚的层成立。证明把 SU12 末项用 SU13 截尾，再删掉低于 \(d\) 的部分。反向由有界区间立即得正下端。

对径时 SU4 的第三项乘 \(e^{cR}\) 就是 \(m(s)-1+o(1)\)，第二项同乘后为 \(m(R)-m(s)+o(1)\)。三项的符号分别可由有限式核实。

## 5　稀有集上的全谱窗

取同一空间，\(\psi_i\) 为正时间非零谱的正交归一本征基。对固定 \(\delta>0\)，令
\[
  E_\delta=1_{\lambda_i\ge\delta},\quad
  F_\delta(x)=\left(\sum_{\lambda_i\ge\delta}|\psi_i(x)|^2\right)^{1/2}.
\]
\(E_\delta\) 表示谱投影，求和保留重数。由 SU7，\(\operatorname{rank}E_\delta=O_\delta(1)\)。以下四件事沿任意给定发散子列等价。

1. 对某个固定 \(s\in(0,R)\)，\(h\sqrt{r_s}\to0\) 依概率成立。
2. 对每个固定 \(v>0\)，\(\|(W_v-I)g\|_2\to0\)。
3. 对每个固定 \(\delta>0\)，存在单片集 \(H_\delta\)，使 \(\mu(H_\delta)\to0\)，而
   \[
       \int_{H_\delta^c}F_\delta^2\,dx\to0.                      \tag{SU15}
   \]
4. 对每个固定 \(\delta>0\)，\(\|E_\delta g\|_2\to0\)。

由 SU12–14，条件 1 等价于 \(m(s)=1+o(1)\)。此时
\[
  \|(W_{s/2}-I)g\|^2=m(s)-2m(s/2)+1=o(1)
\]
由 SU9 即得。对任意固定 \(v>0\)，在 \(\lambda\le C\) 上
\(\left|e^{v\lambda}-1\right|\le C_{s,v}\left|e^{s\lambda/2}-1\right|\)，零谱部分也成立，得 2。逐点正性与向量三角不等式给
\[
 W_v F_\delta\ge
  \big(\textstyle\sum_{\lambda_i\ge\delta}e^{2v\lambda_i}|\psi_i|^2\big)^{1/2}
      \ge e^{v\delta} F_\delta .
\]
故
\[
  (e^{v\delta}-1)\langle g,F_\delta\rangle
       \le\|(W_v-I)g\|_2\sqrt{\operatorname{rank}E_\delta}.       \tag{SU16}
\]
取 \(H_\delta=\{F_\delta>g\}\)，左端重叠同时控制 \(\mu(H_\delta)\) 和外部积分。由 3 及 Cauchy，\(\langle g,F_\delta\rangle=o(1)\)，从而 4。由 4，
\(m(s)\le e^{s\delta}+e^{cs}\|E_\delta g\|^2\)，再送 \(\delta\downarrow0\) 即回到 1。正窗内某个本征函数与 \(g\) 正交本身不足以说明集中。SU16 同时用整个窗并对每个分量按实核传播。

换 \(R\) 而不换空间时，CL14 给 \(\|g_R-g_{R'}\|_2=o(1)\)。上述等价式及任一固定 \(m(v)\) 的极限不变。若 \(c\ge c_0>0\)，真空本征函数也包括在 SU15 内，故 **高态在普通片下全部稀有** 和 **单弧典型代价严格超过两份对数** 是同一分支。若 \(c\to0\)，条件 3 对每个固定窗最终为空，SU5 给对径的有率版本。这里的正指数是共同校准后的 \(\lambda\)，绝对能量 \(E_i=c-\lambda_i\) 仍非负，不能把正指数叫作质量。

### 5.1　同时压住正负两侧，还可排除乘法组合

这一步也适用于负指数窗。不能把 SU16 的系数改成绝对值直接使用。写 \(\Pi\) 为 CL31 中的块投影，底为整片 Haar，核包括星类。加权绝对值算子 \(N_v\) 的核为 \(|W_v(x,y)-\Pi(x,y)|\)，绝对值逐点取。则
\[
 \langle g,N_vg\rangle=m(v)-1+o(1),\qquad
 \|N_vg\|_2^2
 \le 4\langle g,N_vg\rangle+\|(W_v-I)g\|_2^2.                  \tag{SU17}
\]
首式用 SU8 处理同号部分，另计星类的投影质量 \(p_*=o(1)\)。第二式逐点用 \(0\le N_vg\le 2g+(W_v-I)g\)，乘 \(N_vg\) 积分，再用 \(2ab\le a^2+b^2\)。因此
\[
 \|N_vg\|_2^2\le 2[m(v)-1]+[m(2v)-1]+o(1).
\]
如需缩至同一时距，利用 \(m(v/2)\ge1-o(1)\) 及谱上
\(\|(W_v-I)g\|_2\le(1+e^{cv/2})\|(W_{v/2}-I)g\|_2\) 可得
\[
 \|N_vg\|_2^2\le [4+(1+e^{cv/2})^2][m(v)-1]+o(1).              \tag{SU18}
\]

令 \(\mathbf f\) 的全部分量是单位本征向量，指数落在
\(D\ge|\lambda_i|\ge\delta>0\)。总数 \(d=O_{D,\delta}(1)\)，\(F=\|\mathbf f\|\) 逐点取欧氏模。记 \(\Lambda=\operatorname{diag}(e^{v\lambda_i})\)，
\[
  a=\min_i e^{v\lambda_i},\quad b=\min_i|e^{v\lambda_i}-1|.
\]
空窗略去。由 \((W_v-\Pi)\mathbf f=\Lambda\mathbf f-\Pi\mathbf f\)，
\[
 \int g\|\Lambda\mathbf f-\Pi\mathbf f\|\le\sqrt d\|N_vg\|_2 .
\]
再左乘 \(\Pi\)，它保正、固定 \(g\)，对该向量一范为收缩。得到
\[
 \boxed{\quad
  {a b\over 1+b}\int g F\le\sqrt d\,\|N_vg\|_2 .\quad}         \tag{SU19}
\]
这给正负两侧统一、可以任取固定 \(0<v<R\) 的读数下端。若 SU15 的等价条件成立，每一组正负有界离零窗均可取**一个**稀有集 \(\{F>g\}\) 同时捕获。有限多个窗口取并仍然成立。若沿同一类序列选定目标窗，不得在 \(D\to\infty\) 或 \(\delta\downarrow0\) 后还把这些系数当作原统一常数。

还有不需分解谱基的整带形式。任取固定时长 \(v_1,\ldots,v_k>0\) 及层依赖乘法算子 \(L_j\)，其模至多一。由 SU17–18，若信号消失，则
\[
 \sup_{|f|\le g}
 \|W_{v_1} L_1\cdots W_{v_k} L_k f
            -\Pi L_1\cdots\Pi L_k f\|_2=o(1).                  \tag{SU20}
\]
从右到左换，\(|\Pi L_j f|\le g\)，第 \(j\) 项代价至多
\(e^{c\sum_{a<j}v_a}\|N_{v_j}g\|_2\)。投影之间的每一次读数都保留。这里没有对各 \(W_{v_i}\) 取全算子范数误差。全范数可以由一个在普通片上稀有的正指数方向保持正下端。

### 5.2　完全不读号的反查

上面的窗口还可由一张有界片词的**积分配对**替代。\(L_f\) 表示实乘子，\(|f|\le1\)，令 \(V(v,f)=\langle fg,W_v fg\rangle\)。对不同固定正时距 \(v,w\)，
\[
 \begin{split}
 |V(v,f)-V(w,f)|
 &\le\langle g,(N_v+N_w)g\rangle\\
 &=m(v)+m(w)-2+o(1).
 \end{split}                                                       \tag{SU21}
\]
右端可直接用 SU14 读取，无需投影词。实际上令 \(f=1\) 并令较短时距在原限之后趋零，夹逼即取到首项。若能在某个 \(f\) 上给非消失的时距差，就排掉两侧所有离零窗都隐藏的分支。\(V\) 是对 \(g\) 的开放两端配对，不可偷换成 \(\rho_R^v\) 的对角关联。

## 6　同谱的正半群与输入边界

取 \(h\) 个状态，任一逐元正单位向量 \(f\)，固定 \(c>0\)，计数底上
\[
             W_s=I+(e^{cs}-1)ff^\top .
\]
一切正时长逐元严格正，谱和迹不依赖 \(f\)，\(Z_v=h-1+e^{cv}\)。若 \(f_i=1/\sqrt h\)，则 \(m(s)=e^{cs}\)。两根各自端点相等而两份号不同的概率趋一，此时 \(h\sqrt{r_s}=h(e^{cs}-1)/(h+e^{cs}-1)\)。若 \(f_1^2=1-h^{-1},\ f_i^2=1/[h(h-1)]\) 于其余点，\(g_R(i)^2=[1+(e^{cR}-1)f_i^2]/Z_R\)，故 \(\langle f,g_R\rangle=O(h^{-1/2})\)，\(m(s)=1+O(h^{-1})\)，首根集中在第一点。两者的 \(c_R\) 相同，半次信号的极限不同。再让均匀例的 \(c\downarrow0\)，可见 SU5 的 \(O_{\Pr}(c_R)\) 阶一般不可换成小 \(o\)。这些是同一空间上的正半群，未实现 Wilson 原作用或跨形状换轴。

[移动窗 UW1–6](math_tools/handoffs/2026-12-15/physical-surgery134/WINDOW.md) 另给一个无需找号的有率版本。它允许检验任意重数的谱窗，使用真空归一后的 \(E\)，并从两个普通热迹逼出一个同时捕获所有窗内向量的原片稀有集。[GG22 口径](math_tools/handoffs/2026-12-15/physical-surgery134/REPORT.md) 属于另一条峰支。QR1–9 核对分析侧的有限码与所有子网格反向费用，QR10–12 验证整表二次运输的假发散和分块一次运输的平方上端。另三份同轮独立稿分别处理[多盒与中心中性乘法](math_tools/handoffs/2026-12-15/physical-algebra134/README.md)、[实际壁的换接与有限记录](math_tools/handoffs/2026-12-15/physical-flux134/README.md)、[长盒单个整数标记](math_tools/handoffs/2026-12-15/physical-dilation134/README.md)。

**三种对照与未付前提。** SU1–6 与 UW1–4 是正核的结论，不区分群。SU7 以后及 UW5–6 还用原史中的高热秩及压强控制。按 [G §9](math_tools/handoffs/2026-12-15/physical-group120/README.md)，紧 \(U(1)\) 和三个独立紧副本在所列对数轨道上，固定磁分量已使 \(V/X\) 留正下端，不给普通 S1。三色自由 Maxwell 有能量 \(2\pi/x\)，方盒 \(x=Y\) 乘 \(Y\) 为 \(2\pi\)，固定 \(Y\) 先令 \(x\to\infty\) 却趋零。不能换序。四维共形窗口（如 Banks–Zaks 或热边界的 \(\mathcal N=4\) 候选）若同放大的有限盒有固定非平凡有界热表，则没有 \(h\to\infty\) 的本分支，亦不能凭本判据推出正隙。有限物理 \(Z_c\) 上的三维 Ising 解禁闭临界不服从这里全部边同时放大的限序。这里没有证明原作用的 S1、\(b_n\to0\)、稀有集外的窗口质量、GG22 的统一物理上端或有限纵长 32 初值。未证四维正隙。

## 7　复算

在本目录执行 \(\texttt{OPENBLAS_NUM_THREADS=1 python3 -B check.py}\)。程序用有限正矩阵、随机生成的有限表和可控尾部的显式式子检查 SU3–6、SU10–14 的代表极限、UW1–6 的有限格代数、QR1–12 的归一化、常数及上端。包括单位真空与非恒真空，同谱双例，不等臂误套对径式的失败例。程序没有取物理极限、重建未给出的 Wilson 量或采集新生产场。
