# 同一根电边的全部荷随裸耦合的运动

本页用原 Wilson 权。接 [CASIMIR (1)](../../2026-12-12/neutral-growth/CASIMIR.md)
及 [TILT (3)](../../2026-12-12/neutral-growth/TILT.md)，这里两档耦合允许任意接近。
\(G\) 为正维紧连通群，固定忠实酉表示 \(D\)，以归一实迹 \(P\) 在单位元的
负 Hessian 作度量。记 \(d=\dim G\)，\(D\oplus\bar D\) 的归一角色就是 \(P\)。
设 \(t\) 是电耦合，\(\lambda\) 为群自身的优势最高权，\(d_\lambda\) 为表示维数。
\[
 a_\lambda(t)=\int_G e^{t(P-1)}\overline{\chi_\lambda}/d_\lambda,\qquad
 c_\lambda=a_\lambda/a_0,\qquad r_\lambda^2=C_\lambda
              =|\lambda+\rho|^2-|\rho|^2 .
\]
\(\rho\) 表半正根和。全体 \(a_\lambda(t)>0\) 对 \(t>0\) 成立。
幂级数各项乘 \(e^t\) 后非负，且忠实表示与其对偶的系数生成分点的自伴代数，
由 Stone–Weierstrass 与 Peter–Weyl 正交，每个类型都在某个幂中出现。

**结论。** 存在只依赖群和表示的 \(c>0,t_0<\infty\)，
对全部 \(t\ge t_0\) 及同时所有 \(\lambda\ne0\) 有
\[
 {d\over dt}\log c_\lambda(t)\ge
              c\,{C_\lambda\over t(t+r_\lambda)} .                    \tag{14}
\]
在 \(r_\lambda/t\) 充分小时，一致有
\[
 {d\over dt}\log c_\lambda(t)={C_\lambda\over2t^2}
                  [1+O_G(t^{-1}+r_\lambda^2/t^2)] .                   \tag{15}
\]
\(t_0\) 在此没有数值化。已在 [FOREST](FOREST.md) 单独处理不连通情形的
领先大耦合预算。此处不用任何连续场存在或质量假设。

## 1　带连续变量的积分

取极大环面李代数，秩 \(l\)，用上述度量识别对偶。令
\[
 p(v)=\sum_\mu w_\mu e^{\mu\cdot v}-1,\qquad
 \mathcal A(v)=\sum_{\sigma\in W}\det(\sigma)e^{(\sigma\rho)\cdot v}
              =\prod_{\alpha>0}2\sinh(\alpha\cdot v/2),
 \quad \Delta(v)=\prod_{\alpha>0}\alpha\cdot v .
\]
\(w_\mu\) 是 \(D\oplus\bar D\) 的权重频率，非负、偶、和一，且
\(\sum w_\mu\mu\otimes\mu=I\)。\(p\) 严格凸，超线性，
故 \(v(x)=(\nabla p)^{-1}(x)\) 定义在整个实空间，实解析且 Weyl 等变。
记 \(I(x)=x\cdot v(x)-p(v(x))\)，\(m=\#\{\alpha>0\}\)，\(d=l+2m\)。

以指数核格的 Voronoi 胞 \(B\) 取环面坐标，\(|B|\) 为 Lebesgue 体积。
Weyl 积分和角色公式将 \(d_\lambda a_\lambda\) 写成
\[
 |B|^{-1}\int_B e^{t p(i\theta)-i(\lambda+\rho)\cdot\theta}
                        \mathcal A(i\theta)\,d\theta .
\]
这里已将共轭交替和的各项换元到同一项，抵消 \(1/|W|\)。
即使 \(\rho\) 不属于群的权格，\(\lambda+\rho-\sigma\rho\)
也都属于该格。整函数在实方向周期，故可把积分平移到 \(\theta-i v\)。
例如沿平移方向对积分求导，所得全导数按对面周期相消。
设 \(x=(\lambda+\rho)/t,\ v=v(x)\)，则
\[
 d_\lambda a_\lambda=e^{-tI(x)}t^{-l/2}G_t(x),\quad
 G_t(x)={t^{l/2}\over |B|}\int_B
  e^{t(p(v+i\theta)-p(v)-ix\cdot\theta)}\mathcal A(v+i\theta)\,d\theta . \tag{16}
\]
只对格上的 \(x\) 做了平移。右端第二式对任意实 \(x\) 定义延拓。
它为实函数，由 \(B\) 的对称性，有
\(G_t(\sigma x)=\det(\sigma)G_t(x)\) 及 \(G_t(-x)=(-1)^mG_t(x)\)。

## 2　包括 Weyl 墙的误差

对每个固定球 \(|x|\le R\)，任意固定 \(k\)，有
\[
 G_t=G_\infty+O_{C^k}(t^{-1}),\qquad
 t\partial_t G_t=O_{C^k}(t^{-1}),\qquad
 G_\infty={(2\pi)^{l/2}\mathcal A(v(x))\over
              |B|\sqrt{\det p''(v(x))}} .                             \tag{17}
\]
\(\partial_t\) 在这里保持 \(x\) 固定。实部衰减由
\(\sum w_\mu e^{\mu\cdot v}(1-\cos(\mu\cdot\theta))\)
控制。因表示忠实，闭胞上只在原点为零。故它一致下界为
\(c_R|\theta|^2\)。任意 \(x\) 导数作用到相位上，常数项和一次项仍为零。
插入在原点邻域恒一的光滑偶截断，外部连同 \(t\) 和 \(x\) 导数指数小。
内部以 \(y=\sqrt t\,\theta\) 代换。相位为
\(-p''(v)[y,y]/2-it^{-1/2}p'''(v)[y,y,y]/6+O(t^{-1}|y|^4)\)，
振幅为 \(\mathcal A(v)+it^{-1/2}\mathcal A'(v)y+O(t^{-1}|y|^2)\)。
在 \(|y|\le t^{1/12}\) 展开到一次，余项连同所述导数由
\(t^{-1}(1+|y|^{2k+10}) e^{-c'_R|y|^2}\) 的常数倍控制，适当减小 \(c'_R>0\)。
具体可把相位的线性和常数先相减，用二阶积分余项写成 \(y\) 的二次型，
系数依赖 \(v,i y/\sqrt t\)。再对 \(t^{-1/2}\) 微分两次即可，导数至多多出六次幂。
\(t\partial_t\) 是 \(-t^{-1/2}\partial_{t^{-1/2}}/2\)。
外尾由高斯估计，截断导数只在外尾起作用。所有一次项为奇函数，积分消失，得 (17)。
以同样方式可继续到任意固定阶，只留下 \(t^{-1}\) 的整数次幂。

每个根超平面上 \(G_t\) 消失。对单位法向 \(e\)，
若 \(f(y)=0\) 于 \(y\perp e\)，则
\(f(y+se)/s=\int_0^1\partial_e f(y+use)\,du\)。
除去一个因子后，其它超平面上的消失由稠密点延续。如此逐个除去
\(\Delta(x)\)，每次仅需多一个导数，在球内完成，无最小壁距。
记 \(H_t=G_t/\Delta\)。它是光滑偶函数，(17) 对 \(H_t\) 仍成立，
极限 \(H_\infty\) 换成 \(G_\infty/\Delta\)。
后者在任一固定球上有严格正下端。确实，\(v\) 的导数为正定矩阵，
对每个根，\(v\) 在相应超平面上保持该平面，故
\((\alpha\cdot v(x))/(\alpha\cdot x)\) 延拓到壁上仍有严格正下端。
再用 \(2\sinh(s/2)/s\ge1\) 即得。
由维数公式，全部优势格点在固定球内满足
\[
        a_\lambda(t)=\Delta(\rho)t^{-d/2}e^{-tI(x)}H_t(x).            \tag{18}
\]
无根时空积为一。

## 3　固定表示求导

现在固定 \(\lambda\)，令 \(x_0=\rho/t\)。在 (18) 对 \(t\) 求导，
注意 \(x=(\lambda+\rho)/t\) 也随 \(t\) 变。
\[
 \partial_t\log a_\lambda(t)=p(v(x))-{d\over2t}
       +t^{-1} B_t(x),\qquad B_t=(t\partial_t-x\cdot\nabla)\log H_t .
\]
式 (18) 在固定格点的整段 \(t\) 上成立，故可这样求导。
\(B_t\) 在固定球上一致有界于 \(C^2\) 且偶，
\(p(v(x))=|x|^2/2+O(|x|^4)\)。
减去平凡型，注意 \(|x|^2-|x_0|^2=C_\lambda/t^2\)，非零
\(C_\lambda\) 有正下端。因此
\[
 \partial_t\log c_\lambda
 ={C_\lambda\over2t^2}
    +O_G((|x|^2+|x_0|^2)/t+|x|^4+|x_0|^4)
\]
给出 (15)。对 \(\eta\le|x|\le R\)，其中 \(\eta>0\) 固定，
\(p(v(x))\) 有正下端，故同样可给 (14)。
最后 \(M=\max|\mu|>0\)。若 \(|x|>R\)，取 \(R>4M+2|\rho|\)，
则 \(e^t a_\lambda\) 的所有正系数的次数 \(n\) 满足
\(n\ge|\lambda|/M\)，因最高权是 \(n\) 个原权之和。
从而 \(\partial_t\log a_\lambda\ge|\lambda|/(Mt)-1\)，
而 \(\partial_t\log a_0\le0\)。此区间给 (14) 的线性尾。至此所有表示共用一个 \(t_0\)。

## 4　可直接替换的有限格结论

若 \(t_0\le u\le t\)，则以 \(e^{t(P-1)}\) 作未归一电卷积，
\[
  0\preceq {K_u^{\rm el}\over a_0(u)}
  \preceq {K_t^{\rm el}\over a_0(t)}
   \exp\left[-c\sqrt{\mathcal C}
       \log{1+\sqrt{\mathcal C}/u\over1+\sqrt{\mathcal C}/t}\right].
                                                                    \tag{19}
\]
\(\mathcal C=-\Delta_G\)。这是在每个不可约块积分 (14)，
右侧在平凡块按连续值一计算。
可任意选取电层、每层任意选边及下降量。
丢去额外荷罚，用 [COMPACT (2)](COMPACT.md) 的张量化和 Schatten 比较，
\[
 E_{\rm W}\exp\left(\sum_e(t-u_e)(1-P(Y_e))\right)
              \le \prod_e {a_0(u_e)\over a_0(t)} .                   \tag{20}
\]
乘积遍历所有被修改的几何电面。上端是这些面完全独立时的值，
保留原 Gauss 和磁面，不要求面集分离。因此 (12) 对紧连通群在
\(\beta\ge2t_0\) 时成立，允许每条森林边各选一个时间侧，仍只付
\([a(\beta/2)^2/a(\beta)]^r\)。此处 \(a\) 为 [FOREST](FOREST.md)
的 \(\int e^{\beta P}\)，与 \(a_0=e^{-\beta}a\) 只差约定。
对基本 \(SU(2)\) 沿用已知的任意正耦合版本，毋需以未知阈值替代已知数值。

各向同性普通四维矩形上，令 \(\mathcal P\) 为**任意**一组不同基本面。
把每张 \(ij\) 面对半分给 \(i,j\) 两个可作时间的方向，将四份 Hölder
指数都取四，每一方向 (20) 只改电面。对 \(0\le2\lambda\le t-t_0\)
得到
\[
 E_{\rm W}\exp\left(\lambda\sum_{p\in\mathcal P}(1-P(Y_p))\right)
       \le\left({a_0(t-2\lambda)\over a_0(t)}\right)^{|\mathcal P|/2}. \tag{21}
\]
任意稀疏面集可按实际可用方向选择更小的负担。
\(t\) 趋于无穷时，给定 \(v>1\)，在 (21) 取 \(2\lambda=t(1-1/v)\)，
则
\[
 \Pr\left\{\sum_{\mathcal P}t(1-P)\ge vd|\mathcal P|/2\right\}
   \le\exp\{|\mathcal P|[-d(v-1-\log v)/4+o(1)]\}.
\]
此上端没有去除全部磁面后的额外体积因子，但也不等于物理热压差。
(19) 的归一是单根电卷积的平凡块。夹半磁权后，物理首根随耦合变化，
不能据此断言除以首根后的整层算子仍保持这样的单调性。
