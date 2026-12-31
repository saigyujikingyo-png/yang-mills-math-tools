# 原半圆两端的经典预测与 \(1/k\) 门槛

本页只用**普通 Wilson 概率**的条件分布。没有量子通道，没有对细格全片的维数付费。
先给真实全迹的有限格上端，再指明尚缺的一个低温概率估计。
时间 \(s=2h\)，原片 \(x,y\) 按概率 Haar 取密度，沿用
[STRIPS](STRIPS.md) 的首根及 \(T,K_s,T_x\)。
置
\[
   f(x,y)=T^h(x,y)/\sqrt{K_s},\qquad
   P(x,y)=f(x,y)^2,\qquad p(x)=\int P(x,y)\,dy,\qquad
   v_x(y)=\sqrt{P(y|x)}.
\]
\(P\) 正是**同一个原 Wilson 周期格**在相距半圈两张空间片上的边缘，
\(p\) 是其单片边缘。可用未除首根的两半圆乘积再归一得到它。
同一振幅作为积分算子有 \(\|f\|_{\rm op}^2=1/K_s\)。
以下 \(A_i\) 是 \(x\) 上的空间带，\(a_i=x|_{A_i}\)。
\(p_i,p_{ij}\) 表示相应单带和两带的概率密度。

## 1　一个在原条件概率下的回返读数

给定 \(a_i\)，其余 \(x\) 分别按 \(p(dx|a_i)\) **独立**重抽两次。
比较两个输入给出的另一端条件分布，取其亲和度，再平均，
\[
\begin{split}
  m_i(a_i;y)&=\mathbb E[v_X(y)|a_i],\\
  U_i&=\mathbb E\|m_i(a_i;\cdot)\|_2^2\\
     &=\mathbb E_{a_i}\mathbb E_{x,x'|a_i}
        \frac{\mathcal L^{s}(x,x')}
             {\sqrt{\mathcal L^{s}(x,x)\mathcal L^{s}(x',x')}} .
\end{split}                                                        \tag{C1}
\]
因 \(\langle v_x,v_{x'}\rangle\) 消去首根和全迹，末行成立。
每个被平均数介于零和一之间。这里的 \(x'\) 与 \(x\) 共用**整条带**，
带外按原单片条件抽取，不能逐链独立 Haar 替换。

对两两分离的 \(k\ge2\) 条带，
任一对在两个方向的未读间隙 \(b_{ij},c_{ij}\) 均至少两格，
这里其它带在只看这一对时也计入间隙。令
\[
  B_{ij}=2S_x((b_{ij}-1)/2)+2S_x((c_{ij}-1)/2)-S_x(n).
\]
则有
\[
 \boxed{\quad
    \sum_{i=1}^k U_i\le
       1+2K_s^{-1/3}\sum_{i<j}e^{B_{ij}/3}.
   \quad}                                                          \tag{C2}
\]
特别，若它们是同一带的平移，\(U_i=U\)，\(B_*=\max B_{ij}\)，
\[
 \boxed{\qquad
   U>1/k\quad\Longrightarrow\quad
   \log K_s\le B_*+3\log\frac{k-1}{U-1/k}.
   \qquad}                                                         \tag{C3}
\]
用到的是两带的**乘积分布支配**，不需要同时支配 \(k\) 条带。

### 证明

把 \(v_x(y)\) 和 \(m_i(a_i;y)\) 都看作
\(L^2(p(dx)\,dy)\) 中的向量。后者是前者的正交投影。
展开 \(\|v-\sum_i m_i\|_2^2\ge0\)，得到
\[
        \sum_i U_i-1\le 2\sum_{i<j}\mathbb E_{p_{ij}} g_{ij},\qquad
        g_{ij}(a,c)=\langle m_i(a;\cdot),m_j(c;\cdot)\rangle .
\]
\(0\le g_{ij}\le1\)，而**独立两带**给
\[
     \mathbb E_{p_i p_j} g_{ij}
        =\|\mathbb E_p v_X\|_2^2
        =\|f^*\sqrt p\|_2^2\le 1/K_s .                            \tag{C4}
\]
由 [STRIPS (Q1)](STRIPS.md) 对原链值作局部测量，
有 \(p_{ij}\le e^{B_{ij}}\sigma_i\sigma_j\)，
\(\sigma_i,\sigma_j\) 为概率密度，不要求等于实际边缘。
连续群的读数按可测集的乘法投影取迹，故支配在几乎处处成立。

任意 \(0\le g\le1\)，若 \(r\le e^B \sigma\tau\) 为联合概率，
边缘为 \(p_1,p_2\)，则
\[
       \int r g
       \le e^{B/3}\int
       (p_1p_2 g)^{1/3}(r\sigma/p_1)^{1/3}(r\tau/p_2)^{1/3}
       \le (e^B\int p_1p_2 g)^{1/3}.                               \tag{C5}
\]
第一步只在两个边缘都正处使用，第二步为三项 Hölder。
后两因子的三次方各自积分至多一。结合 (C4) 即证。
这里若把 \(\sigma_i\) 擅换成 \(p_i\)，通常会错误地省掉三次方根。

## 2　不必知道最优预测器

任取只看 \(a_i\) 的条件概率密度 \(q_i(y|a_i)\)。
写 \(P_i'(x,y)=p(x)q_i(y|a_i)\)，并令
\[
 z_i=\tfrac12\|P-P_i'\|_1,\qquad
 A_i'=\int\sqrt{P P_i'} .
\]
由逐带 Cauchy 有 \(U_i\ge (A_i')^2\ge(1-z_i)^2\)。
还可直接对任意一对使用以下更好的重叠估计，
\[
 \boxed{\quad
   F_{ij}:=\int(P P_i' P_j')^{1/3}
       \ \le\ (e^{B_{ij}}/K_s)^{1/3},\qquad
   F_{ij}\ge 1-z_i-z_j .
 \quad}                                                            \tag{C6}
\]
令 \(q=\int\sigma_i q_i,\ w=\int\sigma_j q_j,\ l=(q+w)/2\)，都是 \(y\) 的概率密度。
则
\[
        \int\sqrt{P p l}\le1/\sqrt{K_s},\qquad
        \int\frac{P_i' P_j'}{p l}
          \le e^{B_{ij}}\int\frac{qw}{l}\le e^{B_{ij}} .
\]
第二个积分在 \(l=0\) 时取零，联合支配保证分子亦几乎处处为零。
用 \(2/3,1/3\) 两个权重作 Hölder，正好给 (C6) 第一式。
第二式用三者的逐点最小值。实际也可把 \(B_{ij}\) 换成
\[
             2\log\int\sqrt{\mathbb E_p q_i(y|a_i)q_j(y|a_j)}\,dy
\]
用于第一式，只需把 \(l\) 选为该被积函数的归一化。
若积分为零，\(F_{ij}=0\) 而该版本不给上端。
这允许用更小的实测两带相关费用。

还有任意 \(k\) 的总变差条件。令 \(h_i=\min(1,P_i'/P)\)，
则 \(\mathbb E_P h_i=1-z_i\)。
对任意 \(0\le h_i\le1\)，有
\(\sum_i h_i-1\le\sum_{i<j} h_i h_j\)，
例如对独立成功概率 \(h_i\) 的 Bernoulli 和用逐值不等式。
又 \(h_i h_j\le(P_i'P_j'/P^2)^{1/3}\)，故
\[
        \sum_i(1-z_i)-1
             \le K_s^{-1/3}\sum_{i<j}e^{B_{ij}/3}.                \tag{C7}
\]
即使每带都只有很小的预测重叠，只要其**和严格超过一**就有全迹上端。
在两条相对四分之一带上取平移预测器，
只要求 \(z<1/2\)，所得上端为 \(B_{12}-3\log(1-2z)\)。
这里是带外 \(x\) 与整张 \(y\) 的**平均联合预测误差**，
不需对罕见边界取最坏值。

取 \(q_i=P(y|a_i)\)，Jensen 还给
\[
       \log K_s\le B_{ij}+
           I(X_{\overline {A_i}}:Y|X_{A_i})
          +I(X_{\overline {A_j}}:Y|X_{A_j}) .                      \tag{C8}
\]
这两个条件互信息全是原 Wilson 经典概率上的量。

## 3　每个原相的充分条件及门槛检查

用 [STRIPS 第 5 节](STRIPS.md) 的原盒 \(R\)、同一指定提取、
物理时间 \(s/d_N\sim C_0\log R\)。任意固定 \(k\) 条平移的带，
带及相邻间隙都占固定正比例，可对宽度向下取整并保留平移。
按该节 (Q6) 的纸面输入有 \(B_*=O_k(R\log R)\)，限每盒充分深的原格。
下列任一条件在任意大原盒的任意深原格成立即可，
其中 \(0\le\alpha<3\)：

* \(U\ge 1/k+\exp[-R^{\alpha+o(1)}]\)。
* 只读各带的经典预测器满足
  \(\sum_i(1-z_i)\ge1+\exp[-R^{\alpha+o(1)}]\)。
* 一对带满足 \(F_{ij}\ge\exp[-R^{\alpha+o(1)}]\)。

则由 (C3)、(C6) 或 (C7) 及
[第 83 轮 CONE (7)–(9)](../../2026-12-12/physical-cone83/CONE.md)
的全部原前提，
\[
                    \Delta_\xi\ge\min(3-\alpha,2)/C_0
\]
对每个原指定支撑相成立。反过来若无共同正隙，
取任何使 \(C_0 g<2\) 的小正 \(g\) 和相应有谱相，
则在充分大的原盒及各自充分深的原格上，
每个这样的 \(U\) 至多为
\(1/k+\exp[-c_g R^{3-C_0g}]\)。
没有证明所需的严格超额。无需从给定 \(U\) 逆推出任何单独指定相的有限格首矢。

门槛不能只用 (C4) 和独立带条件向下移。
在 \(d\times d\) 两个坐标上取
\(F=(I\otimes J+J\otimes I)/2\)，其中 \(J_{ab}=1/d\)。
这是首根一、非负核、正半定的半圆振幅，\(\operatorname{Tr}F^2=(d+1)/2\)。
两坐标在单片上独立均匀。条件 \(v_{a,c}(y)\) 正比于
\(\mathbf1_{y_1=a}+\mathbf1_{y_2=c}\)。
直接平均给两带各 \(U=(d+3)/(2(d+1))\)。
只看 \(a\) 时让 \(y_1=a\)、\(y_2\) 均匀，预测重叠为
\(1/2+1/[d(d+1)]\)。两者均趋于 \(1/2\)，全迹却无界。
若要求严格正核，可与 \(J\otimes J\) 按趋零比例混合。
这是抽象有限核检查，不是十月原群上的反例。
本页全部有限格不等式亦适用 \(U(1)\)，区分群的任务留在实际低温读数。
