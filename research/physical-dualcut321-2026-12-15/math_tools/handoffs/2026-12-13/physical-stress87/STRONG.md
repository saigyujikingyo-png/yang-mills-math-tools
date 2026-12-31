# 正时间缓冲中的强 OPE 和紧支撑伸缩检验

本节把 [双时距消去](DIFFERENCE.md) 加强到反射范数。关键在于镜像侧也有两点同时靠近。只对固定间隔的旁观者作截断不足以估计这个范数。以下使用同一十月提交的较强中间结论，并在每次使用时固定标签和截断级数。

## 1　一般的反射范数估计

取有限个固定场标签，工程度和为 \(d\)。把它们放在以 \(b e_0\) 为中心、半径 \(M r\) 内，任两点距离至少 \(\eta r\)，记成正时间词 \(A_r\)。\(M\) 有限，\(\eta>0\)。记 \(P_D A_r\) 为同一原读者的 OPE 截至 \(D\) 级的中心点线性组合。以下 \(\|\cdot\|_b\) 是在这个位置读出的 OS 反射范数。任意固定 \(0\le\theta<1,\ c_0>0,\ \epsilon>0\)，当 \(b\ge c_0r^\theta\) 时，有
\[
 \boxed{\displaystyle
   \|A_r-P_D A_r\|_b
      =O\!\left(r^{(D+1)(1-\theta)-d-\epsilon}\right).}           \tag{41}
\]
常数可以对全部所列位置、混合表和各相共用。若有相同时刻但不同位置的近槽，用该表在分离点的连续性逼近。

**源码和量词。** 所需的 Services 是 [WilsonExistence](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157) 同一组见证中 [Independent.Core.services](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/Core.lean#L18-L23) 的字段。取负对数尺度 \(T=-\log r\)。在 [Orbits.all_rate](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Orbits/Separated.lean#L13-L28) 中用簇内参数 \(a=1\)，簇中心到外槽的参数为 \(\theta\)，外槽内部间隔参数为 \(c\ge\theta\)。[位置条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Shape.lean#L18-L24) 分别允许不小于常数乘 \(r^\theta,r^c\) 的距离。原 [RateLE](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Rate.lean#L21-L25) 给任意正幂损失。其 [formula 和 trunc](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Orbits/System.lean#L51-L75) 正是同一中心的有限 OPE 余项。若外槽总工程度为 \(e\)，截断 \(N\) 的余项与这些外槽的配对为
\[
 O(r^{(N+1)(1-\theta)-d-ce-\epsilon}).
\]
这个中间结论允许位置和读者沿任一趋零列改变。若一致性失败，可取一列相反见证直接应用它。其同页 coefficient_rate 给每个第 \(j\) 级系数 \(O(r^{j-d-\epsilon})\)。

**证明。** 先多展开至 \(N=2D+1\)。将 \(R_N=A_r-P_N A_r\) 只放在反射内积的正侧，将另一侧拆为两类。

* 外槽为镜像的整个 \(A_r\) 时，取 \(e=d,\ c=1\)，得指数 \((N+1)(1-\theta)-2d\)，下文均允许任意小正损失。
* 外槽为镜像的一个中心场时，取 \(e=j,\ c=\theta\)。再乘中心系数的 \(r^{j-d}\)，得指数 \((N+1+j)(1-\theta)-2d\)，只会更好。

两者合并便得 \(\|R_N\|_b^2=O(r^{2(D+1)(1-\theta)-2d-\epsilon})\)。剩下 \(D<j\le N\) 的有限个中心场，其正时距 \(2b\) 的范数至多 \(O(r^{-\theta j-\epsilon})\)。可在 \(b=c_0r^\theta\) 用该标签两点的零级 OPE 及系数界，再用时间平移收缩，\(\theta=0\) 时只需固定分离的有界性。故所乘系数给 \(r^{j(1-\theta)-d}\) 的幂。各处预先用更小的正损失，得 (41)。

## 2　奇级的消去

令 \(A=\operatorname{diag}(0,1,-1,0)\)，在 \(x=b e_0\) 处定义正时间双槽
\[
  \mathcal O_{r,M}(x)=r^4\int_{S^3} J_{M(n)}(x+rn)\,D(x)\,d\Omega(n),
          \qquad M(n)=nn^\top\ \text{或}\ I_4 .
\]
对每个选择都有一个与相、时间和中心无关的实数 \(a_M(r)\)，使
\[
 \boxed{\displaystyle
   \|\mathcal O_{r,M}(x)-a_M(r)D(x)\|_b
                 =O(r^{\,2-6\theta-\epsilon}),\qquad b\ge c_0 r^\theta .} \tag{42}
\]
同样的结论适用于 [TRACE (17)](TRACE.md) 中生成 \(B_r\) 的双槽 \(\Theta(x+rn)[n^\top A J(x)n]\)，它有自己的 \(a_M(r)\)。系数可直接取一个固定参考读数
\[
 a_M(r)=
  \frac{\langle D(-b_*e_0)\mathcal O_{r,M}(b_*e_0)\rangle_{\rm mix}}
       {C_{\rm mix}(2b_*)}\quad(b_*>0).
\]
没有用到它在零距的极限。

除 [DIFFERENCE (26)](DIFFERENCE.md) 外，还需五级的同一结论。对 [径向 jet 的齐次性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Jet.lean#L51-L54) 和 [turn_value](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Jet.lean#L98-L101) 代入 \(-I\)，第 \(j\) 种坐标受 \((-1)^{j+2}\) 作用。这正是 [原工程度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Polynomial.lean#L52-L65) 的奇偶性。故五级参考空间中全反演偶的部分只含原四级多项式。由于 [参考作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L81-L89) 经 [Register.mirrorGroup](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Register.lean#L48-L51) 在 [真实商上下降](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Null.lean#L138-L150)，在五级商的像中也至多有一份对角无迹表示。这里可先从商取任一线性提升，再用有限群平均，故取商不会增加重数。而 [DiffPlan 的级间嵌入](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Differential.lean#L58-L70) 给出非零的一份，仍是同一个真实 \(J_A\)。这些步骤都只用带符号坐标置换，不将全部连续旋转从参考多项式直接下降。

在 (41) 用 \(D_{\rm cut}=5,\ d=8\)，再乘 \(r^4\)。对每个方向按 [DIFFERENCE §3](DIFFERENCE.md) 取有限群平均，前五级所留必为一个 \(J_A\) 的倍数。对旋转后的近槽应用 (41) 时，余项可按[原截断的旋转和平移协变](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Nesting/Motions.lean#L37-L48)识别。等价地，计算每个旋转项的余项范数时把整个配对转回去，连同那一侧的反射外槽一起转。上述间隔不变，(41) 的证明逐字可用。这一步无需宣称转动正时间半空间保持原 OS 范数。

在每个轨道上先把未知倍数改成上面的固定参考配对。改动量由 \(\theta=0\) 的范数估计及 Cauchy–Schwarz 得 \(O(r^{2-\epsilon})\)。在 \(b\ge c_0r^\theta\) 上乘 \(D\) 范数至多再付 \(O(r^{-4\theta-\epsilon})\)。最后以实际连续的参考配对作角积分，三角不等式给 (42)。其中所有常数均可吸收进任意较大的正损失。

## 3　指数小截断可在未知谱底下读取精确值

继续用 [DIFFERENCE (24)](DIFFERENCE.md) 的记号。固定 \(t_0>0\)，在 (42) 取 \(b_*=t_0/2\)，令 \(p=(\xi,t),\ t\ge t_0\)。记
\[
 K_p=\frac{\sqrt{C_\xi(2t-t_0)}}{C_\xi(t)} .
\]
取 \(\theta=0\)，对任意 \(0<\gamma<2\)，两时距的同一截断在充分小后满足
\[
 \boxed{\displaystyle
 |V_p(r)-V_q(r)-(L_p-L_q)|
                 \le 2r^{2-\gamma}\,(K_p+K_q).}                 \tag{43}
\]
若 \(q=(\mathrm{mix},t_0)\)，右边可以删掉 \(K_q\)。证明只需把所讨论的端点放在正时间 \(t_0/2\)，旁观者放在负时间 \(-(t-t_0/2)\)。右边的平方根正是旁观者的反射范数。由 (42)，每个原径向小球的归一配对误差至多 \(r^{2-\gamma}K_p\)，与参考读数共用 \(a_M(r)\)。另一端用时间反射，再用原精确散度公式即可。

对固定读者 \(\log K_p=o(t)\)，因为两处 Laplace 率相同，指数部分相消。于是对任意 \(\kappa>0,\ r_t=e^{-\kappa t}\)，任意 \(0<\gamma'<2\)，固定一个参考 \(q\)，有
\[
 V_p(r_t)-V_q(r_t)=L_p-L_q+
              O(e^{-(2-\gamma')\kappa t}),\qquad
 \boxed{\displaystyle m_D=\lim_{t\to\infty}
                    \frac{V_p(r_t)-V_q(r_t)}t .}                 \tag{44}
\]
(44) 去掉了 (28) 的截断上限。这里的指数误差是对有限 \(t\) 的响应 \(L_p-L_q\) 而言。到谱下端的收敛仍没有统一速率。两时距 \(t,2t\) 相减也给相同极限。

还可避免指数小的内球。\(K_p\) 随 \(t\) 非降，因为 \(\partial_t\log K_p=\mu(t)-\mu(2t-t_0)\ge0\)。在 (29) 的全段 \(v\in[t,4t]\) 中取
\[
 r_t=\left[(1+t)(1+K_{p(4t)}+K_q)\right]^{-1/(2-\gamma)} .
\]
于是 \(\log(1/r_t)=o(t)\)，(29) 的误差上界可换为 \(6\log2/(1+t)\)。减少 \(r_t\) 的幂可以取得任意固定逆幂精度。以上每个参数都在原物理极限后选取。

## 4　真正的反射正平方

取 \(x=te_0/2\)，\(d_t=[D(x)]\)。令 \(\chi\) 是实光滑截断，在 \(B(x,t/8)\) 内为 1，支撑于 \(B(x,t/4)\)。设
\[
 A_{t,r}=\int_{|z-x|>r}
      \left[\chi(z)\Theta(z)+\sum_{a,b}z_b\,\partial_a\chi(z)J_{ab}(z)\right]
         D(x)\,d^4z,\qquad 0<r<t/8 .
\]
积分始终在严格正时间内。其 OS 向量可由分离词的 Riemann 和取得。记 \(\Pi_t\) 为 \(d_t\) 所张一维空间的正交补投影。对任一 \(t_0>0,\ t\ge t_0\) 和充分小的 \(r\)，有
\[
 \boxed{\displaystyle
 \left|\,\frac{\|\Pi_t[A_{t,r}]\|}{\sqrt{C(t)}}-
                  \frac t2\sqrt{\operatorname{Var}_{C,t} E}\,\right|
     \le\frac{r^{2-\gamma}}{\sqrt{C(t)}}.}                        \tag{45}
\]
此处方差用原曲线 \(C\) 的正时间能量谱。证明可先同任一负时间旁观词配对，对 \(\chi z_b J_{ab}\) 作散度。由小球平移通量及径向项得
\[
 [A_{t,r}]=-(t/2)[\partial_0D(x)]-[\mathcal O_{r,nn^\top}(x)] .
\]
这些配对决定 OS 向量。投影消去 (42) 的整个未知倍数。又 \(-[\partial_0 D(x)]=H d_t\)，这里 \(H\) 表示正能生成元，由时间平移的热半群与分离点导数识别。于是 (45) 成立，投影范数平方等于
\(\|[A_{t,r}]\|^2-|\langle d_t,[A_{t,r}]\rangle|^2/C(t)\)。

若能在原混合表的所有充分大 \(t\) 上控制
\[
          \|\Pi_t[A_{t,r_t}]\|+r_t^{2-\gamma}
                    \le\sqrt{3C(t)/2},\qquad r_t\downarrow0 ,
\]
即由 [EXPOSED (13)](EXPOSED.md) 得共同正隙。例如 \(\gamma=1/2\) 与 \(r_t=(1+t)^{-1}\sqrt{C(t)/(1+C(t))}\) 时，(45) 的误差至多 \((1+t)^{-3/2}\)。这是只含两个、三个和四个紧支撑分离槽的正平方检验。控制它的统一大小仍需要实际动力学估计。

