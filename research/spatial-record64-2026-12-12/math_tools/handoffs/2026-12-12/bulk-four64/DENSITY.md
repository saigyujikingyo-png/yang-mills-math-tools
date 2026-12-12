# 同一真实 Run 的全图主项达到平方根以下的对数余量

采用 [GREEN](GREEN.md)、[SMOOTH](SMOOTH.md) 的原固定墙内盒与 [HESSIAN](HESSIAN.md) 的多层结果。下文
\[
  \ell=\log(2+\beta),\qquad
   S=\lfloor\sqrt\beta\,\ell^{-17/4}\rfloor,\qquad
     T=T_r\le\sqrt\beta\,\ell^{-6},\qquad K=J_r,\qquad
                    \sigma=\frac1{K\sqrt\beta}.
\]
原格周期、各步参数及末步周期 \(n_r\) 均在 [CALENDAR (333)](../bulk-two62/CALENDAR.md) 的同一条 Run 上。\(U_0\) 为原 Wilson 场，\(P\) 为最后实际加噪前的边表，\(W\) 为末输出。至少走一步，\(r\) 可随截止改变。目标为
\[
 \boxed{\qquad
     c\frac{(\log K)^3}{K^2}
      \le\frac{I([U_0];[W])}{n_r^4}
       =\frac{I(U_0;[W])}{n_r^4}
      \le\frac{I(P;[W])}{n_r^4}
      \le C\frac{(\log K)^3}{K^2}.
 \qquad}                                                        \tag{492}
\]
下端与等号保持 [BROAD (365)](../bulk-two62/BROAD.md)、[第 63 轮 DENSITY (411)](../bulk-three63/DENSITY.md)。特别 (365) 允许的最大累计倍率为 \(\sqrt\beta\,\ell^{-6}\)，包含本页范围。以下只证上端。

## 1　不删去预测的高阶非线性

固定一个合格原墙，内点按 (391) 的整个切片给定，\(u=E_\mu A\)。反向依赖在 (486) 的内区内，中间噪声取球限制 \(|z_i|\le\rho=\ell/\sqrt\beta\)，末噪声不在这些条件中。在 [PREDICTION §2](../bulk-three63/PREDICTION.md) 的同一局部逐层规范里，真实预测的对数为 \(\mathfrak p(A,z)\)。中间噪声按起点共轭在新代表中抽取，条件律恰是原切片与各中间球噪声的乘积，见 (409) 前的条件化。该论证只需原角上端 \(a=C_*\ell^3/\sqrt\beta\)、\(K^2 T a=o(1)\) 和整行的实际读取范围。三者在本页仍成立。

令 \(X=A-u\)，在同一代表内置
\[
          v_t=u+tX,\qquad y_t=t z,\qquad 0\le t\le1 .
\]
每一对 \((v_t,y_t)\) 都在 [HESSIAN](HESSIAN.md) 的小分支内。这个插值只用于函数微分，不更换 \((A,z)\) 的抽样律。对任一输出实坐标 \(\varphi\) 有
\[
 E\varphi(A,z)-\varphi(u,0)
   =\int_0^1 E\left[
      \sum_e X_e\partial_{A_e}\varphi(v_t,y_t)
        +\sum_{j<r,\ e} z_{j,e}\partial_{z_{j,e}}\varphi(v_t,y_t)
                         \right]dt .                              \tag{493}
\]
第二和从 \(j=1\) 开始，求和包含颜色坐标。后文所有导数取在同一个 \((v_t,y_t)\)。

原场一项在给定噪声下用 [GREEN (476)](GREEN.md)。得到
\[
      \frac{t}{\beta}E\,\operatorname{Tr}
                     (K^{\rm D}D^2_A\varphi)
         -\sum_e E[\bar R_e\partial_{A_e}\varphi]
                                    +O(e^{-c\ell^2}).
\]
由 (487) 及 (393)，第一项绝对值至多 \(C T\ell^{10/3}/\beta\)。第二项用支撑至多 \(C(KT)^4\) 根原边、(489) 的二范数上端 \(C/T\) 及 (476) 得
\[
   \left|\sum_e E[\bar R_e\partial_{A_e}\varphi]\right|
            \le C T^{-1}(KT)^2 a\ell/\sqrt\beta
            \le C T\ell^{14/3}/\beta .
\]
仅有该根末行的支撑进入 Cauchy，虽非同时给定所有原盒，仍可对每一行使用。在 (476) 取乘积球截断时，所需一二阶微分有固定幂上端。对未收缩的二阶项也可由 (488)–(489) 的链式法则直接计入 \(C\beta^C\)，因各步和路径数量按正权总量计费。

对第 \(j\) 层球噪声，令 \(\kappa_j=b_0\beta_{j-1}\asymp\beta\)。单位半径以内有
\[
 \nabla_z\{\kappa_j s_G(e^z)-\log j_G(z)\}
            =\kappa_j(z+\epsilon_j(z)),\qquad
       |\epsilon_j(z)|\le C(|z|^3+|z|/\kappa_j).
\]
这是单边价格二次项、反演对称及 Haar 的 Taylor 公式。按每根边球内的真实角密度，乘在 \(\rho/2\) 内为一、\(3\rho/4\) 外为零的光滑截断分部积分。被删去项及截断导数项总计 \(O(e^{-c\ell^2})\)，因为角价格在小球上可与平方距离比较，\(\kappa_j\rho^2\asymp\ell^2\)，所有所读边及微分至多固定幂。由此，第 \(j\) 层在 (493) 中贡献
\[
 \frac{t}{\kappa_j} E\operatorname{Tr} D^2_{z_j}\varphi
        -E\sum_e\epsilon_j(z_{j,e})\partial_{z_{j,e}}\varphi
                                  +O(e^{-c\ell^2}).
\]
这里 \(\epsilon_j\) 以整根边的 Lie 输入计算，求和按对应颜色配对。由 (487)、(489)，两项合计模至多
\[
        C p_j\ell^{10/3}/\beta
                     +C K^2p_j(\rho^3+\rho/\beta).
\]
用 \(\sum_{j<r}p_j\le T\sum_{j\ge1}3^{-j}\)，与原场项合并，在所有上述合格墙与球条件下有
\[
   \boxed{\qquad
        |E\mathfrak p_e(A,z)-\mathfrak p_e(u,0)|
                                  \le C T\ell^{14/3}/\beta .
   \qquad}                                                        \tag{494}
\]
这里的预测均值用相同的真实最优站点映射在 \(u\) 处作确定替代，保留其全部高阶依赖。若只把每条长度 \(T\) 的路径作绝对三次余项估计，在该倍率下会失去所需精度。

## 2　均值与波动各自编码

令 \(\mathcal A_i\) 为实际核在平凡连接处的平行平均，\(f=\mathcal A_{r:1}(A-u)\)。仍用 [PREDICTION (409)](../bulk-three63/PREDICTION.md) 的**第二行**，该行证明只用 (361)、(392)、球噪声强凸性及 \(S^{-1}\|Y\|_2\le C\|dY\|_2\)，故在新参数下给
\[
    \|(\mathfrak p_e-E\mathfrak p_e)-f_e\|_{L^2}
         \le \frac C{\sqrt\beta}
                            \left(K^2 S a+\frac1{K L_r}\right).
\]
确实 (361) 在全段 \(T\le\sqrt\beta\,\ell^{-6}\) 成立。真对数的额外误差为 \(O(Ta)\) 相对量，已包含于 \(C K^2Ta\)。中间噪声的二范数费用用 \(C/(Kp_i)\) 的逐行上端，平方后 \(\sum_{i<r}p_i^{-2}\le C/L_r^2\)。对 \(r=1\) 可删去这笔。

取 (486) 的有限格号，在反向域上重造 \(u_{\rm app}\)。它不必满足精确横截条件，(489) 在全空间小球成立。以 (489) 的原场一范数沿 \(u,u_{\rm app}\) 间直线估计，结合 (494)，得
\[
 \boxed{\quad
  \left\|\mathfrak p_e(A,z)-\mathfrak p_e(u_{\rm app},0)-f_e\right\|_{L^2}
                                      =o(\sigma).
 \quad}                                                          \tag{495}
\]
为核对统一小量，将所用上端除以 \(\sigma\) 得
\[
 C\left(
     K T\ell^{14/3}/\sqrt\beta+
        K^3 S a+L_r^{-1}
       +K^3\sqrt\beta T
            \left[S^2\!\left(a^4+\frac{a\ell}{\beta S}\right)
                                           +\beta^{-3}\right]\right).
\]
用 \(K\le C\ell^{1/3}\)、\(L_r\ge2^{K^2}\)，前两项至多 \(C\ell^{-1}\)、\(C\ell^{-1/4}\)，方括号内的三项乘回系数后至多
\(C\ell^{-3/2}, C\ell^{-21/4}, C\beta^{-2}\)。这些界都在任何允许的步数上一致趋零。

## 3　全图信息的收尾

只需再核对 [第 63 轮 DENSITY (412)–(414)](../bulk-three63/DENSITY.md) 的每一项是否仍有代价。大胞边长取
\(M_0=\lfloor c S/(100T)\rfloor\)，其中 \(c\) 为 (486) 的常数。则 \(M_0\gtrsim \ell^{7/4}\)，\(K=o(M_0)\)，所有内键的反向支撑及其小胞插值都落在指定内盒。任一指定胞边缘失效概率仍为 \(C e^{-c'\ell^2}\)，因为只需 [GREEN](GREEN.md) 开头扩大范围后的 (391) 和该胞固定幂数目的中间噪声球。各胞的原图读取可重叠，最后顶点规范按胞拼接，全局未同时给定全部墙或好事件。

中心化线性 \(f\) 的 (412) 证明不使用 \(S\) 的旧值，只用 (393)、(392) 以及 [TRAIN (339)](../bulk-two62/TRAIN.md) 的真实居中数字分解。对于
\(k_0=\lceil C_2\log K\rceil,\ r_0=\lfloor c_2\sqrt{K k_0}\rfloor\)，每个小胞仍可按 (413) 编码为 \(\widehat f\)。用
\[
              \widehat P_e=\exp(\mathfrak p_e(u_{\rm app},0)+\widehat f_e)
\]
作为末步参考中心。由 (495) 和原小胞截断、舍入界，内部成功键在本胞规范中的均方费用至多 \(C\sigma^2\)。总格号全部由末噪声以前的原样本得出。同一份实际历史上的末噪声按起点共轭后仍有原乘积条件律。用 (414) 的逐键参考测度，跨大胞边、周期边与失败胞保留独立 Haar 参考，得到
\[
 \frac{I(P;[W])}{n_r^4}
    \le C\left[
        \frac{1+\ell^5}{M_0^4}+\frac{k_0^4\log K}{r_0^4}
        +K^{-2}+\frac\ell{M_0}+\ell e^{-c'\ell^2}\right]
          \le C'\frac{(\log K)^3}{K^2}.
\]
其中 \((1+\ell^5)/M_0^4=O(\ell^{-2})\)，\(\ell/M_0=O(\ell^{-3/4})=o(K^{-2})\)。这证明 (492)。由 [CALENDAR (334)](../bulk-two62/CALENDAR.md)，在本页条件下取最大合法步数时 \(r\to\infty\)，并有
\(\log T/\log\beta\to 1/2\)。这是累计倍率的对数指数，并不表示 \(T/\sqrt\beta\to1\)。
