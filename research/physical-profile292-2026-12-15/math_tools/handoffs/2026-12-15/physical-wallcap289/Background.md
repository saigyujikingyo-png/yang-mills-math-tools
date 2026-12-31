# 逐层线性墙差和角谱可在同一份背景中混合

沿 [WA1–12](Wall.md)、[AS1–13](Spectrum.md) 与 [IP1–2](Product.md)。本页的充分条件无需支撑信息，也不需先给出小盒。它可单独用在全表，也可作为 IP1 的背景。同一配对的同一层中，允许一些方向用实际墙差、其余方向用下端角谱。

## 1　线性算子

给逐层选好号的 \(b\)，令 \(A=\log b\) 为可测主对数，\(|A_i|\le\pi\)。在全部改层切片的纯虚四元数直和实空间用计数二范。写 \(T=\nabla_V^*\nabla_V\)、\(\mathcal D(F)=\langle F,T F\rangle\) 同 AS1。定义正半定的 \(H\) 和 \(K\) 为
\[
 \begin{aligned}
 \langle F,H F\rangle
  &=(\ell+\beta/R^2)\mathcal D(F)
    +\rho\sum_{\text{层},s}\frac1{s^2}
      E_{r,q}\sum_{i,d}\left|\delta_d^q(\operatorname{Ad}_{H_{-,r}}F)(i)\right|^2,\\
 K&=a_R(T),\qquad
 a_R(\lambda)=\lambda[1+\log_+\min(R,\lambda^{-1/2})]^3 .
 \end{aligned}                                                       \tag{IB1}
\]
墙上的档、平均、方向、搬运严格取 WA1，\(H_{-,r}\) 是过去时键积。\(a_R(0)=0\)。给定
\[
 \begin{aligned}
 \mathcal B(A)&=\min_{F,G}
       \{\rho\|A-F-G\|_2^2+\langle F,H F\rangle+\langle G,K G\rangle\}\\
 &=\left\langle A,(\rho^{-1}I+H^{-1}+K^{-1})^{-1}A\right\rangle .
 \end{aligned}                                                       \tag{IB2}
\]
第二式在 AS4 的下端好集上成立。由 AS4，\(T\) 严格正。若 \(w=\rho(A-F-G)\)，驻点即 \(HF=KG=w\)，代回便得到第二式，无须两矩阵交换。坏下端只用第一式并按 SKT9 丢去。对 \(\mathcal B(A)\) 充分小，得 IP2 和单独的 WI3（无局部部分时不付其删失误差）。具体地，IP2 右端的 \(\varepsilon\) 可取 \(C_p\mathcal B(A)\)。常数与选表无关。

只用 \(G\) 得 AS1。只用 \(F\) 时等于对 \(H\) 每个本征值 \(x\) 以 \(\rho x/(\rho+x)\) 截顶。只看 \(A\) 下端角差的 \(\mathcal D\) 并不能控制 IB1 中的第二项。[SP1](Spike.md) 的实例仍须另行检查实际两端。

## 2　墙差项的速度

在 [RB8–10](../physical-fourpath286/Interpolation.md) 的块上用 \(F\) 的标量模和 \(\mathcal D\) 代替主角和 \(E\)。由 AS4，
\(\|F\|_2^2\le C_p L\mathcal D(F)\)。由 \(|\,|F_i|-|F_l|\,|\le|F_i-\operatorname{Ad}_{V_e}F_l|\)，RB9 的镜像 Fourier 尾完全相同。按原 \(u_i\) 锥函数及 \(l_s^2=1+\log_+(R/s)\)，令
\[
 F^s_i=\operatorname{pr}_{C_*l_su_i}F_i .
\]
则
\[
 \sum_Q U_Q^2+\sum_e|\nabla u|^2\le C_p\mathcal D(F),\qquad
 \mathcal D(F^s)\le C_p l_s^2\mathcal D(F),\qquad
 \|F-F^s\|_2^2\le C_p L e^{-6l_s^2}\mathcal D(F).                \tag{IB3}
\]
这里 \(U_Q\) 表扩大块的锥函数上端。直接比较两投影半径即给中式，不用群对数的逆 Lipschitz 性。WA4 的跨档共同权可取
\(a_i=\min(1,|F_i|^2/(C_1\ell U_Q^2))\)，其证明和 WA5–10 的几何检验不变。于是用 WA11 过去墙路、RB14 的下取整和平均速度造顶点场 \(B_F\)，把 RB15 的外层标量截断乘到顶点场上。只有 WA12 的主项须换成 IB1 的墙差项。确实比较短直段与两条长直段后，从 \(F^s\) 换回 \(F\) 只需 IB3 的末式，二幂合计由
\(\sum_s s^{-2}e^{-6l_s^2}\le C/R^2\)
支付。余下是 IB1 的线性差本身。既不需要任一给定 \(F\) 的角上限，也不对 \(e^F\) 再取主对数。

由 WA 的邻点、同档、换档及单面四项估计，在实际门槛好集上，\(B_F\) 的梯度和面价加权平方费用除 \(L\) 后至多 \(C_p\langle F,H F\rangle\)。把外层截断的梯度也计入时，用顶点场在固定法向点的切向二范 \(\le\|F\|_2\)，因路径对切向的相对移动与起点无关，可用 Jensen 后按平移计数。该项为 \(C\beta\|F\|_2^2/(L R^2)\)，亦由 IB1 支付。根点用 IB3 取 \(s=1\)，
\[
 \rho\|F-B_F(0,0,\cdot)\|_2^2\le C_p\langle F,H F\rangle,\qquad
          \|B_F\|_\infty\le C_p\sqrt{\ell\mathcal D(F)} .         \tag{IB4}
\]

## 3　同一根速度

给 \(G\) 按 AS6–11 的分频构造 \(B_G\)，外层标量截断也乘入各带顶点值。那些估计在任意给定 \(G\) 下只用 \(\langle G,K G\rangle\)，AS5 的极小性仅用于限制原来的总费用。于是 \(B_G\) 的相同两类平方费用除 \(L\) 后、根点 \(\rho\|G-B_G(0,0,\cdot)\|_2^2\) 和 \(\|B_G\|_\infty^2\) 合计至多 \(C_p\langle G,K G\rangle\)。

用 RB15 的同一标量 \(f\)，取 \(B=B_F+B_G\)，法向边速度 \(D_l=(df)_l B\)，首墙接缝直接用 \(A\)。于是
\[
 \rho\|A-B(0,0,\cdot)\|_2^2+\sup_v|B(v)|^2\le C_p\mathcal B(A).
                                                                    \tag{IB5}
\]
每张面的共同轴取 \(B\) 在首点的值，沿面搬运时各边误差由两份梯度之和控制。\(df\) 绕面和为零。按 RB17 的 \(N_f,M_f\) 估计，普通平方和或乘 \(v_f\) 后的平方和对两份之和至多分别支付两倍。首墙接缝误差用 IB5，触及固定次，\(v_f\le2\)。所以在同一开槽好集及下端好集上
\[
              \rho\sum_f(N_f^2+M_f^2v_f)\le C_p\mathcal B(A).
\]
RB17 及 [IP2 后的说明](Product.md) 给全部所需上端。只有一次从中点出发的指数换元。两份顶点场按 RB16 读取同一批较早的动键和未改的原键，和仍保持三角次序。\(F,G\) 的求解只读下端、未改过去墙和给定表值，所以保持 Haar 及原带宽。直接作为全表检验时，按 RB21、SKT35 及 SKT4–5 归一即可。

## 4　只对低频收取完整能量

对整张实际 \(g\) 取校正后的主对数 \(A\)，不预限 \(E(g)\)。写
\[
 \begin{aligned}
 \mathcal P(A)&=\min_F\{\rho\|A-F\|_2^2+\ell\mathcal D(F)\}
          =\left\langle A,\frac{\rho\ell T}{\rho I+\ell T} A\right\rangle,\\
 F&=\rho(\rho I+\ell T)^{-1} A .
 \end{aligned}                                                       \tag{IB6}
\]
在 \(\beta\asymp L\) 时，频率 \(\lambda\gg1/\ell\) 的贡献只需该带实际角平方之和乘固定常数。对 \(\mathcal P(A)\) 充分小，得到以下几条替换。

1. **实际长条检验。** 只要 \(\mathcal P(A)+\mathcal A_R(c,g)/L\) 充分小，就有 WI3。确实，在 AS4 好集上对 \(F\) 用 IB3 前的 RB9，取 \(r=\ell\) 和任意给定小 \(\gamma>0\)，则
\[
   \rho\sum_i |F_i|^2\mathbf1_{|F_i|>\gamma}
                   \le C_p\beta\mathcal D(F)e^{-6\ell}=o(1).
\]
令 \(\widetilde g=e^F\)。由群指数的非扩张性，
\(\rho\sum |g_i-\widetilde g_i|^2\le\mathcal P(A)\)。每个端点在所有长条中的归一权和至多 \(C\rho\)，故
\[
 \left|\sqrt{\mathcal A_R(c,g)/L}
            -\sqrt{\mathcal A_R(c,\widetilde g)/L}\right|
                  \le C\sqrt{\mathcal P(A)}.                     \tag{IB7}
\]
对任意限项子集同样成立。两端 \(|F|\le\gamma\) 时由主对数 Lipschitz 得出线性长条差上端，其余用大角平方和，若仅一端大，另端的模至多该大端模。故 IB1 取 \(F\)，IB2 取 \(G=0\)，给
\(\mathcal B(A)\le C_p(\mathcal P(A)+\mathcal A_R(c,g)/L+o(1))\)。

2. **长条费用在少数后选盒集中。** [IL1](Local.md) 及其后固定比例的 WI3 中，\(E\le c/\ell\) 可以改成 \(\mathcal P(A)\le c\)。确实以 \(\widetilde g\) 作局部导数检验的参考场，按 [ID2](Approx.md) 只需 \(\rho\sum|g-\widetilde g|^2\) 有界。IL2 按 \(\theta(\widetilde g)\le |F|\)、AS4、上面的大角尾及 \(E(\widetilde g)\le2\mathcal D(F)\) 成立。原两端仍按 \(g\) 相接。因此 \(\mathcal A_R[\cdot]\) 对 \(\widetilde g\) 大的事件有 IL1 的同一删失，IB7 用于实际 \(g\) 的指定盒即可。其余低费用部分按第 1 条构词。

3. **整片标量条件。** [IC4、IC7](Center.md) 的 \(LE\ell\) 可改成 \(L\mathcal P(A)\)。用 \(\theta_i^2=|A_i|^2\le2|F_i|^2+2|A_i-F_i|^2\) 即得。首项在 IC5 中按 IB3 的块参数和 RB9 尾，次项只按每点权和 \(O(\beta)\)。于是 IC8–10 的能量假设也可改成 \(\mathcal P(A)\le c_0\)。

4. **支撑在任意后选的 WI1 单盒。** 同样只查 \(\mathcal P(A)\le c_0\) 即得 WI3。先扩到 \(n\asymp (L\ell)^{1/4}\)。取切向线性截断 \(\chi\) 在该盒内为一，半边 \(2n\) 外为零。令 \(\widehat g=\exp(\chi F)\)。因为支撑外 \(A=0\)，ID1 误差仍至多 \(\mathcal P(A)\)。并且
\[
 \rho E(\widehat g)
     \le C\rho\mathcal D(F)+C\rho n^{-2}\|A-F\|_2^2
       \le C\mathcal P(A).
\]
这里切向过渡边的截断差乘外侧的 \(F\)，外侧 \(A=0\)。在半边 \(4n\) 的局部方盒上，按行望远镜后在外环的 \(n\) 个端点上取平均，有
\[
      \sum_{|i|\le2n}|F_i|^2\le
              C n^2\mathcal D(F)+C\|A-F\|_2^2 .
\]
位置坐标按核心中心平移，望远镜用标量 \(|F|\)。故选 \(D\) 为不超过 \(\min(R,\sqrt L/(2n),\lambda n)\) 的最大二幂，得
\(\rho m(\widehat g)/D^2\le C_{p,\lambda}\mathcal P(A)\)。其中 \(D\asymp R\) 时也可直接用 AS4。IW1 的大角尾由第 1 条得到。按 [ID1–3](Approx.md) 用此参考场构造实际 \(g\) 的开核，即得结论。

IB6 只计算二维下端谱。上述四条仍分别要求实际墙差、局部集中、条件波动或小盒支撑，并未由 IB6 单独得到任意弥散控制的两词替换。
