# 只抬一次分母，给同圆换序一个四分之一次幂误差

沿用同轮 [ONE](../physical-speed94/ONE.md) 的真实 \(R\) 圆和 (84)。
本页与 [SCORE](SCORE.md) 都从近臂的正分母入手。
这里在更早的一处只增加分母，**导数分子始终保持精确**。
原圆的正常数、方差和公平换序位不需改变。
只用 [ONE](../physical-speed94/ONE.md) 本身所用的固定盒正热时迹上端。

## 1　结论

取 \(s>0,\ H=n\delta>0,\ s+H\le R/2\)，
\(s,H\) 离零有固定余量，\(\delta\) 是任意趋零的实际正格长。
两条完整带的空臂为 \(b,d\)，二者都至少为 \(s+H\)。
实读数 \(U\) 可联合依赖两带，移动的是 \(b,d\) 的相反方向。
记 \(A=\mathcal T_R(s,H;\delta)\)，即 (84) 的公平换序后验平方和。
则
\[
 \boxed{\qquad
       |\partial_b\mathbb E_R U|^2
        \le \frac{1+\mathbf1_{\{d<R/2\}}}{H^2}\,
                    A\,\operatorname{Var}_R(U)
                          +C_R \delta^{1/4}\|U\|_\infty^2 .\qquad}    \tag{D6}
\]
常数依赖固定盒和所述时间余量，对格距 \(a\le\delta\)、带宽和读数一致。
因此 [ONE (85)](../physical-speed94/ONE.md) 的加性误差有显式幂次。
(93) 的限序和物理结论保持不变。

## 2　把截断放在分母上

记原转移的首根归一谱幂核为 \(K_l\)，\(Z=\operatorname{Tr} K_R\)，
\(V=\operatorname{Tr}(\mathsf H^2 K_R)/Z\)。
所有撇号均为正谱幂按实时间求导。
按 [ONE (86)](../physical-speed94/ONE.md)，取 \(r\) 为 \(s/2\) 的格点逼近，
有共同正包络 \(\|G\|_{\rm HS}\le C_R\) 使
\[
    0\le K_r\le G,\qquad |K'_r|\le C_R(\sqrt{K_rG}+aG).
\]
它只需真实格点正性、固定邻域的有限阶谱导数上端。
以下 \(1\le M\le a^{-1}\)，最终取 \(M=\delta^{-1/4}\)。
对每对片只作一次
\[
   B_r=\max\big(K_r,\,|K'_r|/M\big),\qquad
   E_r=B_r-K_r\ge0 .
\]
平方完成给出逐点界
\[
  0\le E_r\le C_R(M^{-2}+a/M)G\le C_R M^{-2}G .                      \tag{D7}
\]
因为 \(C_R\sqrt{u}/M-u\le C_R^2/(4M^2)\) 对 \(u\ge0\) 成立。
定义
\[
  B_l=B_r K_{l-r},\quad E_l=E_r K_{l-r}=B_l-K_l,\qquad
  f_l=K'_l/B_l,\qquad
  A_l=\int f_l^2 B_l K_{R-l}/Z .
\]
前两式用核复合，后一比及积分中的乘积逐点取值，
在 \(l=r\) 按定义取 \(B_r\)。
真实正格长给 \(E_l\ge0\) 及 \(B_l\pm K_l'/M\ge0\)，
因为 \(K'_r K_{l-r}=K'_l\) 精确成立。允许 \(B_l\) 不对称。
于是
\[
  |f_l|\le M,\quad
  \|E_l\|_{\rm HS}\le C_R M^{-2},\quad
  \|K_l f_l-K_l'\|_{\rm HS}\le C_R/M,\qquad
  \mathbb E_{p_l} f_l^2\le A_l .                                   \tag{D8}
\]
\(p_l=K_l K_{R-l}/Z\) 为原两片律。
下面的条件方差恒等式允许 \(B_l K_{R-l}/Z\) 有任意有限正质量。

在早期端点，
\((K_r')^2/B_r\le C_R G\)。若 \(K_r\ge a^2G\)，用原包络除以 \(K_r\)。
否则用 \((K'_r)^2/B_r\le M|K'_r|\le C_R MaG\)。
因此 \(A_r\le C_R\)。在对径处还有**精确的**
\[
                  A_{R/2}\le\|K'_{R/2}\|_{\rm HS}^2/Z=V             \tag{D9}
\]
因为 \(K_{R/2}\le B_{R/2}\)。

## 3　只把正桥方差放大

令 \(\omega_l=K_l(z,y)K_\delta(y,y')K_{R-l-\delta}(y',z)/Z\)。
在计算条件方差时把第一项换成 \(B_l\)，得有限正测度
\(\widetilde\omega_l\ge\omega_l\)。该测度下给定 \(z,y'\)，
\(f_l(z,y)\) 的条件均值恰为 \(f_{l+\delta}(z,y')\)，
分子和分母都用同一后继核传播。因此
\[
 \mathbb E_{\omega_l}\big|f_l(z,y)-f_{l+\delta}(z,y')\big|^2
    \le\int\big|f_l(z,y)-f_{l+\delta}(z,y')\big|^2\,d\widetilde\omega_l
    =A_l-A_{l+\delta}.                                            \tag{D10}
\]
该投影也对任意合法的较长格步成立，故 \(A_l\) 沿整个区间递减。

另须比较同一对片上 \(f_l\) 的时间变化。
用两个正格核 \(B_l\pm K_l'/M=(B_r\pm K'_r/M)K_{l-r}\)
替代 [ONE §3](../physical-speed94/ONE.md) 的两个核。
前一因子的 Hilbert–Schmidt 范数由 (D7) 和谱导数界一致控制，
后一因子的时间有 \(l-r\ge s-r>0\) 的固定余量。
对两核分别取 [FISHER (F8)–(F9)](../../2026-12-12/innovations62/FISHER.md)
的平方根增量界，得到
\[
                 \|f_l-f_{l+\delta}\|_{L^2(p_{l+\delta})}
                                  \le C_R M\delta .                 \tag{D11}
\]
具体地，取两核逐点平方根组成向量 \(v\)，差的平方模至多
\(C_R\delta^2 G_1\)，\(\|G_1\|_{\rm HS}\le C_R\)。
单位向量的两坐标平方之差为 \(f_l/M\)，
用 \(|v'|\,|v'/|v'|-v/|v||\le2|v'-v|\)，
再用 \(K_{l+\delta}\le B_{l+\delta}\)。
此处正格包含两端邻域，用到的导数仅为两核在正谱幂中的解析导数。

在原两片律上，导数配对的第一项正好是 \(A_l\)，
因为 \(f_l K'_l=f_l^2 B_l\)。
第二项 \(\int f_l K_l K'_{R-l}/Z\) 由 (D8) 等于 \(V+O_R(1/M)\)。
差商误差由 \(p_l\) 二阶导的 \(L^1\) 上端及 \(|f_l|\le M\) 控制。故
\[
    \delta^{-1}\int f_l(p_{l+\delta}-p_l)
       =A_l-V+O_R(1/M+M\delta).                                    \tag{D12}
\]

## 4　公平位与误差优化

对真实圆上的 \(\Delta=f_l(z,y')-f_l(z,y)\)，
交换后的两个坐标使 \(\Delta\) 反号而 \(\Delta^2\) 不变。
令 \(T(l,\delta)\) 为原公平换序位的后验平方均值，故
\[
 \left|\int f_l(p_{l+\delta}-p_l)\right|
       \le\sqrt{T(l,\delta)}
                \big(\sqrt{A_l-A_{l+\delta}}+C_R M\delta\big)
\]
由 (D10)–(D11) 得出。整个 \(T\) 用的是 \(\omega_l\)。
令 \(u_l=A_l-V-C_R(1/M+M\delta)\)，常数取到 (D12) 的误差上端。
若 \(u=u_{s+H}>0\)，逐点除以 \(u_l\) 再求和，按 (90) 的倒数和得到
\[
       H u\le\sqrt{A u}+C_R\sqrt{A H}\,M\sqrt\delta .
\]
若 \(A\ge H^2 A_r\)，则 \(A_{s+H}-V\le A/H^2\) 已经成立。
否则 \(A\le C_R\)，由
\(2\sqrt{A u}\le H u+A/H\) 连同 \(u\le0\) 的情况得到
\[
       A_{s+H}-V
                 \le A/H^2+C_R\big(1/M+M\sqrt\delta\big).           \tag{D13}
\]
这给 \(M=\delta^{-1/4}\) 的幂次，且没有二幂子列的挑选损失。

在两道空弧上按各自传播的取向读 \(f_b,f_d\)。
按 [ONE §5](../physical-speed94/ONE.md) 与 (D8)，
\[
     \mathbb E_R(f_b f_d)=V+O_R(1/M),\qquad
 \partial_b\mathbb E_R U
       =\mathbb E_R[(U-\mathbb E_R U)(f_b-f_d)]
                                 +O_R(1/M)\|U\|_\infty .
\]
这只用两空弧的 Hilbert–Schmidt 上端、两内带积分核的算子范数至多一。
在乘回任意联合读数时，先逐点取模后再对两带作真实积分。
由 (D8)–(D10)，\(\mathbb E_R(f_b-f_d)^2\le A_b+A_d-2V+O_R(1/M)\)。
若 \(d\ge R/2\)，用 (D9) 去掉 \(A_d-V\)，其余用 (D13)。
平方时交叉误差为 \(O_R(1/M)\|U\|_\infty^2\)，
因为 \(A_b,A_d\le A_r\le C_R\)。得到 (D6)。

## 5　同一证明还能删掉换序位的一部分报告

若取 \(m_l(z,y,y')\) 为该步原公平位的后验条件均值，
则配对 \(\mathbb E[m_l\Delta]\) 只用它在一个更小空间上的投影。
令 \(\mathscr D_l\) 为所有
\(\varphi(z,y')-\varphi(z,y)\) 的闭线性张成，\(\varphi\) 有界，
二范数按 \((\omega_l+\omega_l^\top)/2\) 取。定义
\[
  T_{\rm diff}(l,\delta)
   =\sup_\varphi
      \frac{\big(\int\varphi(p_{l+\delta}-p_l)\big)^2}
           {\mathbb E_{\omega_l}(\varphi(z,y')-\varphi(z,y))^2},
                  \qquad 0/0=0.
\]
它恰是投影到 \(\mathscr D_l\) 的平方范数，
因为分母在交换下不变，而且差分函数本身已经线性闭合到取极限前。
故 \(T_{\rm diff}\le T\)。
(D6) 在 \(A\) 换成 \(\sum_l T_{\rm diff}(l,\delta)\) 后原样成立，
上面只需在第一个 Cauchy 位置作替换，后文的常数无需变化。
由 [ONE §6](../physical-speed94/ONE.md) 的同一见证及原二矩输入，得到
\[
         \sum_{j=0}^{n-1}T_{\rm diff}(s+j\delta,\delta)
                   \ge c_g R^3 e^{-2gs}
\]
在同一 (93) 条件下成立。该检验仍是所有可测差分的上确界。
只在有限几种指定特征上实测的小值不能直接排除正窗。
