# 固定次重复给两只交比同时加一次错号

2026-12-17。以下是主结论。第一种和第二种仍取 [CR1–7](ROOT.md) 的原壳，第二种仍只给两片的指定环区原边。**两种交比的定义、所给资料及其边缘完全不变。** 只在证明内，从第一种的内盒读取更多原场。关键是给号后、固定有限次且相隔正距的乘积比较 [XL4](../physical-slab180/README.md)，控制精度 \(O(1/X)\)。

令 \(D_i\) 为各自条件双副本的正比，\(T_i(k)=\Pr_i(D_i>k)\)。在普通 S1 无界支，
\[
 \boxed{\begin{aligned}
 k_1,k_2=o(M^2)&\quad\Longrightarrow\quad T_1(k_1)+T_2(k_2)\ge1-o(1),\\
 k_1,k_2=o(M^3)&\quad\Longrightarrow\quad
       \sqrt{T_1(k_1)}+\sqrt{T_2(k_2)}\ge1-o(1).
 \end{aligned}}                                             \tag{CR44}
\]
第二行给 \(T_1+T_2\ge1/2-o(1)\)。更一般地，第二行允许任意固定 \(0<\alpha<1\) 的
\[
                   k_1=o(M^{4-2\alpha}),\quad
                   k_2=o(M^{2+2\alpha}).                      \tag{CR45}
\]
所有门槛可取大于等于一。CR44–45 的 \(T_i(k)\) 可原位改用 \(\Theta_i(k)=E_i(1-k/D_i)_+\)。第二行限制 \(O_i(k)=1-\Theta_i(k)\) 的可达值，首行给 \(O_1(k_1)+O_2(k_2)\le 1+o(1)\)。

## 1　真号的一次命中

用 [CR4](ROOT.md) 的 \(Y,R\)，令 \(A=(m,V)\subset H_1\)。本页的 \(A\) 是一份原边资料，近号另写 \(\widehat Y\)。在第一个内壳所围盒中，沿时间取 \(b\) 份平移后的 \(A\)，包括原来的 \(A_1=A\)。例如选 \(0\le t_j<1/32\) 等距并向下取整至偶格，\(t_1=0\)。原两片在 \(\pm1/8\)，所以 \(2b\) 张实际截面两两相隔固定正距，全部落在第一内壳内。各份资料均反读回原来的坐标。这里 \(b\) 为任何先固定的正整数。

令 \(\mu_y={\cal L}(A\mid Y=y)\)。在真实原律下
\[
 {\rm TV}\left({\cal L}(Y,A_1,\ldots,A_b),
                  \sum_y p_y\delta_y\otimes\mu_y^{\otimes b}\right)
                   \le C_b/M.                               \tag{CR46}
\]
先按 [XD67](../physical-diagonal176/MULTI.md) 与 XL4 比较全部 \(2b\) 层，保留远号。每一份自己的两层亦由同式比较至 \(O(1/M)\)。这些乘积按号边缘加权，逐份换回其两层真实联合律。反移时远号改变的概率由 [XD9](../physical-diagonal176/CUTS.md) 的普通轴版至多 \(C/M\)，所以用同一 \(\mu_y\)。本式未把相距趋零的报告当独立。

取 \(0<\alpha<1,\ \tau=M^{-\alpha}\)，对每个号 \(a\) 定义一次命中与给号概率
\[
 E_a=\{A:r_a(A)>\tau\},\qquad
             t_y(a)=\mu_y(E_a).
\]
必有 \(\sum_y p_y t_y(a)=\Pr(A\in E_a)\le p_a/\tau\)。
取 \(0<\kappa<1-\alpha\) 和固定整数 \(n\) 使 \(n\kappa\ge2\)，\(b\ge n\)。对 \(s\) 记录这 \(b\) 份资料，\(t\) 记录外侧的远号 \(y\)。用下列事件拒绝这对记录，
\[
 F(s,t)=
 \left\{\exists a:\quad t_y(a)\le M^{-\kappa},
       \quad \#\{j:A_j\in E_a\}\ge n\right\}.                 \tag{CR47}
\]
原配对下，乘积律逐号作二项式并集，再用 CR46，
\[
            e_F=\Pr(F)\le {b\choose n}M^{1-n\kappa}
                         +C_b/M=O_b(1/M).                     \tag{CR48}
\]
它只排除一个号极少会看到的事件，未要求从 \(s\) 单侧高精度猜全号。

现在把独立第二根的远号 \(Y'\) 代入。令 \(B=\{R>\tau\}\)。只要真实号 \(a=Y\) 累积 \(n\) 次命中，且 \(t_{Y'}(Y)\le M^{-\kappa}\)，该交叉就被拒绝。由 CR46 的条件乘积对称性，第一份命中而总数低于 \(n\) 的概率至多 \((n-1)/b+C_b/M\)。另对独立 \(Y,Y'\) 用 Markov。因此
\[
 \Pr_1(B,\ F(s,t')^c)\le
       \frac{n-1}{b}+\frac{C_b}{M}+M^\kappa\,p_\circ/\tau=:\xi_b .
                                                               \tag{CR49}
\]
这一步不从 \(o(1)\) 的未知误率推 \(O(1/M)\)，两种精度分别用在交叉配对与原配对上。对称地也有撇号版本。

## 2　交比不变

\(s\) 除两壳中的内壳还记录实际 \(A_1,\ldots,A_b\)；外侧记录 \(t\) 包含外壳和 \(Y\)。给两壳，增加的记录只在自己的盒内，故正配对与交换外壳的密度比仍只含原环区的四个配分函数。特别不在第二种实验增给任何新的环区资料。由 [CR27–29](POWER.md)，第一种保留两个原收缩与两张 \(\sqrt\Lambda{\bf1}_F\) 交叉核，得
\[
 E_1\sqrt{RR'/(p_Yp_{Y'}D_1)}\,{\bf1}_{F(s,t'),F(s',t)}
                    \le e_F .
                                                               \tag{CR50}
\]
若只保留第一行的收缩及其对面的 \(F(s,t')\)，另一行及另一对交叉都用 \(\sqrt\Lambda\)，则上式左边换成
\(E_1\sqrt{R/(p_Y D_1)}\,{\bf1}_{F(s,t')}\)，上端为 \(\sqrt{e_F}\)。无需冻结重复报告，也没有把 \(k\) 直接乘进观测误差。

记 \(\pi=\Pr(B),\ \pi_m=\Pr(B\mid m)\)。在 \(B,B'\) 上用 CR49–50，第二种直接沿用 [CR30](POWER.md)，得到
\[
 \begin{split}
 T_1(k_1)&\ge\pi^2-2\xi_b-e_F p_{\max}\sqrt{k_1}/\tau,\\
 T_2(k_2)&\ge E(1-\pi_m)^2-2(\tau+\varepsilon)
                                      -\varepsilon\tau\sqrt{k_2}.
 \end{split}                                                 \tag{CR51}
\]
按 CR45，固定 \(b\) 时最末两项中带 \(k_i\) 的量均趋零。先取原物理层的上下限，随后才令 \(b\) 增大消掉 \(2(n-1)/b\)。由 \(E(1-\pi_m)^2\ge(1-\pi)^2\)，得 CR44 次行与 CR45。只需 \(\alpha=1/2\) 时，取 \(\kappa=1/3,n=6\) 即可。

## 3　线性和式

取 \(\alpha=1/2\)。另取一个 \(\sigma\downarrow0\) 充分慢，使 \(\sigma>\tau\)，\(k_1=o(M^2\sigma)\)。令
\[
 a=\Pr(R\le\tau),\qquad d=\Pr(R>\sigma).
\]
第一种除了两根都 \(R>\tau\) 的贡献，还可计一根 \(R>\sigma\)、另一根 \(R\le\tau\) 的两种次序。它们彼此不交。在前一根用 CR50 单行版，另一根不作任何限制。除 \(2\xi_b+2\sqrt{e_F p_{\max} k_1/\sigma}\) 外，这两种次序也过线。第二种用 CR30 的 \(\sigma\) 版本，故
\[
 \begin{split}
 T_1(k_1)&\ge(1-a)^2+2ad-4\xi_b
           -e_F p_{\max}\sqrt{k_1}/\tau-2\sqrt{e_F p_{\max}k_1/\sigma},\\
 T_2(k_2)&\ge(1-d)^2-2(\sigma+\varepsilon)-\varepsilon\sigma\sqrt{k_2}.
 \end{split}                                                 \tag{CR52}
\]
固定 \(b\)，在 \(k_i=o(M^2)\) 的条件下，除含 \(\xi_b\) 的项，误差均趋零。首两项按两行相加为 \(1+(1-a-d)^2\)。按上述先后次序即得 CR44 首行。换成 \(\Theta_i\) 时先将 \(k_i\) 乘同一慢增无界因子 \(c\)，仍满足相应小量条件，再用 \(\Theta_i(k_i)\ge(1-1/c)T_i(ck_i)\)。这一步可以在取 \(b\) 之前安排。

证明的新增输入只有固定个报告的同号近积及普通时间平移。若只有一次猜测与一次交换，不能据此使用 CR47 的增益。两种实验的交比始终可各自独立计算。该结论未给出任何一张壳在四维原格上的反向上端。
