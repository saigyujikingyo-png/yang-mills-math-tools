# 双边指数核把平方函数能量送回支撑集

本页给 [CUBE (3)](CUBE.md) 一个自足的算子，绕开 [CONSTANT](../physical-flataudit103/CONSTANT.md) 的小圆盘传播。取 \(c=1/4000000,\ W=9\)。

圆上用概率测度。以周期提升在实线上卷积，核本身按 Lebesgue 测度归一。令
\[
 q_s(x)=e^{-|x|/s}/(2s),\quad Q_sg=q_s*g,\quad U_s=Q_sg,\quad
 V_s=-s\partial_x U_s=(\operatorname{sgn}\,q_s)*g .
\]
最后一个核指 \(x\mapsto\operatorname{sgn}(x)q_s(x)\)。记 \(Lg=(V_s)_{s>0}\) 取值于 \(L^2(ds/s)\)，\(Sg=|Lg|\)，\(\mathcal V=\|g-\bar g\|_2^2\)。除单独指明外，带尺度的二重积分采用 \(dx\,ds/s\)。乘子为 \(-ims/(1+m^2s^2)\)，所以
\[
 \iint V_s^2=\mathcal V/2 .                                                  \tag{5}
\]

## 1　两个带权积分

先取有界、非负、非零的 \(g\)。固定尺度省略下标，\(U>0,\ |V|\le U,\ g=U+sV'\)。周期分部积分给
\[
 \int g \frac{V^2}{U}=\int V^2-\frac13\int\frac{V^4}{U^2}
   \ge \frac23\int V^2 .
\]
这对有界可测 \(g\) 也成立，因为 \(V\) 有绝对连续代表。积分得 \(\iint (g/U)V^2\ge\mathcal V/3\)。

下证另一侧。取
\[
 p=15/8,\qquad W_s=Q_s(g^p),\qquad
 B(u,w)=a w^{2/p}-u^{2-p}w,\quad a=p^2/(p-1)=225/56 .
\]
则
\[
 \boxed{\quad \iint (g/U_s)^p V_s^2\le 32000\,\mathcal V .\quad}              \tag{6}
\]
采用的凸域为 \(u>0,\ w\ge u^p\)。该域内 \(B\) 的 Hessian 对 \((h,k)\) 至少为
\[
 b\,w u^{-p} h^2,\qquad b=(2-p)(p-1)/2=7/128 .
\]
确实 \(B_{uu}=2bwu^{-p}\)，而 \(B_{uw}^2/B_{ww}\le bwu^{-p}\) 由 \(w^{2/p-1}\ge u^{2-p}\) 得到。沿直线段从 \((u,w)\) 到 \((u',w')\) 积分两次，记相对此起点切平面的余项为 \(D_B\)。有
\[
 D_B\ \ge\ d\,\frac{w}{u^{p-1}}
               \frac{(u'-u)^2}{u'+u},\qquad d=\frac{4b}{3(4-p)}.             \tag{7}
\]
沿段 \(w_\theta\ge (1-\theta)w,\ u_\theta=u(1-\theta+h\theta)\)，其中 \(h=u'/u\)。换元 \(y=\theta/(1-\theta)\)，再用加权算术几何均值，得
\[
 \int_0^1\frac{(1-\theta)^2\,d\theta}{(1-\theta+h\theta)^p}
 =\int_0^\infty\frac{dy}{(1+y)^{4-p}(1+hy)^p}
 \ge \frac{4}{3(4-p+ph)}
 \ge\frac{4}{3(4-p)(1+h)}.
\]

## 2　从平滑权回到未平滑权

置 \(\rho=2^{-16},\ \gamma=1-\rho^2,\ l=\rho s\)。乘子直接给
\[
 Q_s=(\rho^2 I+\gamma Q_s)Q_l,\qquad
 V_s=\rho V_l+\gamma T_s,\qquad
 T_s=(\operatorname{sgn}\,q_s)*U_l .
\]
令 \(Y_s=(U_s,W_s)\)，
\(\Delta_s(z)=(\rho^2 I+\gamma Q_s)B(Y_l)(z)-B(Y_s(z))\ge0\)。
平均起点为 \(Y_s(z)\)，线性项积分为零。(7) 于是给
\[
 \int_{\mathbb R} q_s(z-y)\frac{(U_l(y)-U_s(z))^2}{U_l(y)+U_s(z)}\,dy
 \le \frac{U_s(z)^{p-1}}{d\gamma W_s(z)}\,\Delta_s(z).
\]
令 \(r=|x-z|/s\)，有 \(q_s(x-y)\le e^r q_s(z-y)\) 以及 \(U_s(z)\le e^r U_s(x)\)。从 \(T_s(x)\) 的奇核内减去常数 \(U_s(z)\)，用带权 Cauchy，另一因子为
\(Q_s U_l(x)+U_s(z)\le(\gamma^{-1}+e^r)U_s(x)\)。故
\[
 \frac{|\gamma T_s(x)|^2}{U_s(x)^p}\ W_s(z)
 \le d^{-1}(1+\gamma e^r)e^{pr}\Delta_s(z)
 \le 2d^{-1}e^{(p+1)r}\Delta_s(z).
\]
将两侧乘 \(e^{-(p+2)r}g(x)^p\) 后对全实线以 \(dx/(2s)\) 积分。右侧留下 \(2d^{-1}\Delta_s(z)W_s(z)\)，两侧消去 \(W_s(z)\)。再对 \(z\) 作圆平均，左侧核质量为 \(1/(p+2)\)，故
\[
 \int (g/U_s)^p|\gamma T_s|^2\le L_0\int\Delta_s,\qquad
 L_0=2(p+2)/d=1581/7.
\]
这里用实线提升，任意 \(s>0\) 保持相同的系数。

由于 \(\int\Delta_s=\int B(Y_{\rho s})-\int B(Y_s)\)，按 \(ds/s\) 积分得
\[
 \iint\Delta_s
 =\log(1/\rho)\big[(a-1)\|g\|_2^2-B(\bar g,\overline{g^p})\big]
 \le \log(1/\rho)(a-1)\mathcal V .
\]
小尺度由逼近恒等和有界收敛，大尺度由圆平均。最后用了 \(B(u,w)\ge(a-1)u^2\) 于上述凸域，这对 \(u=0\) 用连续延拓。

实线核满足 \(q_s\ge\rho q_{\rho s}\)。所以 \(U_s\ge\rho U_l\)，递推式 \(V_s=\rho V_l+\gamma T_s\) 在权 \(g^{p/2}/U_s^{p/2}\) 下第一项的范数因子至多 \(\rho^{1-p/2}=1/2\)。具体地，先迭代 \(j\) 次，余项的加权平方积分至多
\[
 \rho^{j(2-p)}\iint g^p U_{\rho^j s}^{-p} V_{\rho^j s}^2 ,
\]
不能直接预设此无穷积分有限。可在任意固定 \(s\) 紧区间先送 \(j\to\infty\)，因 \(|V_l|\le U_l\le\|g\|_\infty\) 且 \(p<2\)，余项趋零。其余各项在整个尺度轴上按 Minkowski 求几何和，再放开紧区间，得
\[
 \iint (g/U_s)^p V_s^2\le
 4 L_0\log(1/\rho)(a-1)\mathcal V\le32000\,\mathcal V .
\]
用 \(\log 2<7/10\) 可核对末项。

## 3　支撑集、重叠与弱型

若 \(g\) 支撑在 \(G\)，两项带权估计和 Hölder 给
\[
 \mathcal V/3\le
 \left(\int_G(Sg)^2\right)^{1-1/p}(32000\,\mathcal V)^{1/p}.
\]
于是 \(\mathcal V\le C_G\int_G(Sg)^2\)，可取 \(C_G=1500000\)，由 \(3^{15}32000^8<C_G^7\) 验出。对一般非负 \(g\in L^2\) 先截去高值，再由 (5) 取限。

任意非负 \(f\in L^2\)，取 \(G=\{Sf\le f\},\ g=f1_G,\ h=f-g,\ H=\int\min(f^2,(Sf)^2)\)。由 (5)
\[
 \|1_G Sg\|_2\le\|1_G Sf\|_2+\|h\|_2/\sqrt2
 \le\sqrt{3H/2}.
\]
因此 \(\|f-\bar f\|_2\le (\sqrt{3 C_G/2}+1)\sqrt H=1501\sqrt H\)。下游统一放宽至 \(2000\sqrt H\)。

最后给出所需的弱型。对实线向量核 \(k(x)=(\operatorname{sgn}(x)q_s(x))_s\)，在 \(x\ne0\) 处
\(\|k'(x)\|=\sqrt6/(8|x|^2)<1/(3|x|^2)\)。在圆上按高度 \(u\ge\|g\|_1\) 对 \(|g|\) 取极大二进坏区间 \(I\)，总概率长至多 \(\|g\|_1/u\)。以各自均值替换区间里原值给好部 \(g_0\)，满足 \(\|g_0\|_\infty\le2u,\ \|g_0\|_1\le\|g\|_1\)。其余各块 \(b_I\) 均值零且 \(\sum\|b_I\|_1\le2\|g\|_1\)。在三倍区间外，从核减去以区间中心为源的核。原长 \(\ell\) 按弧度计，以中心为原点，实线差的范数在 \(|x|\ge3\ell/2\) 上至多 \(3\ell/(8x^2)\)，其外积分至多 \(1/2\)。将各周期像之差相加便得
\(\int_{\mathbb T\setminus3I} S b_I\le\|b_I\|_1/2\)，无须单独对未作差的向量核按像绝对求和。
用 (5) 计好部的 \(u/2\) 事件，坏部在三倍区间外用一阶矩，合上三倍区间，概率至多 \((4+2+3)\|g\|_1/u\)。若 \(u<\|g\|_1\) 直接成立。上述论证对 \(L^2\) 输入足够，区间无穷时可先取有限和再用 (5) 取限。
