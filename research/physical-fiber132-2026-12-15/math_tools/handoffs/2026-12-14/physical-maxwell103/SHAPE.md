# 相邻格的静力、矩形曲率和一个带荷能窗

## 1　从静态库仑差到单位格静力

沿坐标轴，采用 [STATIC (8)](STATIC.md) 的条件，\(R^3=o(\beta),\ R=o(L)\)。
有
\[
  \boxed{\quad \beta R^2[V_\beta(R+1)-V_\beta(R)]
                              \longrightarrow C_\tau/(4\pi).\quad} \tag{52}
\]
[同页 (9)](STATIC.md) 所述几何中，以 \(-\ell^{-1}\log W_\ell(R)\)
替换 \(V_\beta\) 仍成立，两个格距用同一 \(\ell\)。

确实，在每个固定格上把时间柱的两个角色沿空间轴切开。
\[
 \frac{\operatorname{Tr} T_{c,R}^n}{\operatorname{Tr} T^n}
      = E\chi_\tau(P_x)\overline{\chi_\tau(P_y)}
      = \frac{\operatorname{Tr} S^{L_1-R}M_\chi^* S^R M_\chi}
                        {\operatorname{Tr} S^{L_1}} .
\]
第一式直接积去给定空间片的时间键，\(P_x,P_y\) 是一整圈时间柱。
第二式的 \(S\) 沿空间第一轴转移，\(M_\chi\) 乘该轴截面上的绕时间角色。
分子谱展开为两根的幂乘矩阵元模方，故关于整数 \(R\) 对数凸。
在每个固定空间盒先取 \(n\to\infty\) 得 \(V_\beta\) 凹。
裸矩形的凹性直接由 [第 102 轮 LINES](../physical-relative102/LINES.md)
换轴给出。于是 \(\beta R(V_\beta(\lfloor tR\rfloor)-C_\tau g_3/\beta)\)
的线性插值在 \(t>0\) 收敛到 \(-C_\tau/(4\pi t)\)。
用两根固定比例的割线夹住 \(t=1\) 的右导，得 (52)。
只对两个格距各用一次 \(o(1/R)\) 再直接相减，精度不够。

## 2　裸矩形的角与形状

以下取 [RECTANGLE (36)](RECTANGLE.md) 的周期条件。
由 [WINDOW (49)](WINDOW.md)，可取
\(N\to\infty,\ N^3\log^{3/2}(2+N)=o(\beta)\)，整数 \(a,b\) 满足
\(a/N\to x>0,\ b/N\to y>0\)。记
\[
 \kappa=\frac1{4\pi^2},\quad c=C_\tau g_3,\quad
 F(t)=2t\arctan t-\log(1+t^2),\quad \Psi(t)=F(t)+F(1/t),
\]
\[
 C_{\rm side}=-2\kappa(1+\gamma_{\rm E})-
        2\sum_{j\ge1} j\{G_4(j e_1)-\kappa/j^2\}.
\]
则有
\[
 \begin{split}
 -\beta\log W(a,b)
  &=c(a+b)-4\kappa C_\tau\log N+f(x,y)+o(1),\\
 f(x,y)&=C_\tau\{2C_{\rm side}-2\kappa\log(xy)-\kappa\Psi(x/y)\}.
 \end{split}                                                       \tag{53}
\]
该式对归一长宽落在任意固定正紧区间内一致，用 \(x=a/N,y=b/N\) 即可。增长条件允许任意固定倍数。
为核对所有系数，定义
\[
 S(a)=\sum_{|j|<a}(a-|j|)G_4(j e_1),\quad
 P(a,b)=\sum_{|j|<a}(a-|j|)G_4(j e_1+b e_2).
\]
(36) 的 \(\mathcal E/2=S(a)+S(b)-P(a,b)-P(b,a)\)。
沿整条直线求和 \(G_4\) 恰为 \(g_3\)，可将连续时间热核沿此轴求和消去。
用 [STATIC §1](STATIC.md) 的远点式，
\(S(a)=a g_3-2\kappa\log a+C_{\rm side}+o(1)\)。
横向距离与 \(a\) 同阶时，
\(P(a,b)\to\kappa\int_{-x/y}^{x/y}(x/y-|t|)/(1+t^2)\,dt
=\kappa F(x/y)\)。这证明 (53)。

## 3　逐格 Creutz 比

令 \(r=x/y\)。即使每次只移动一格，
\[
 \boxed{\quad
 -\beta ab\log\frac{W(a+1,b+1)W(a,b)}{W(a+1,b)W(a,b+1)}
 \longrightarrow
  \frac{C_\tau}{2\pi^2}
       \{1+r\arctan r+r^{-1}\arctan(1/r)\} .\quad}                  \tag{54}
\]
同轴二差满足
\[
 \beta a^2 \{\log W(a+1,b)-2\log W(a,b)+\log W(a-1,b)\}
       \ \longrightarrow\ 4\kappa C_\tau r^{-1}\arctan(1/r).       \tag{55}
\]

**提升精度。** 只在一个方向上作实数延拓。沿 \(a\) 轴的正谱给
\(g(t)=e^{c(Nt+b)/\beta}W(Nt,b)\) 为实指数的非负加权和，
在 \(0<Nt<L_1\) 有定义。零根项在内点消失。
令 \(h(t)=-\beta\log g(t)+4\kappa C_\tau\log N\)。
\(h\) 凹。由 (53) 在整数网格上的收敛及凹性，得到每个正紧区间内
连续延拓的一致收敛，斜率由两侧更宽区间的割线控制。
该区间内 \(g\to1,\ |g'|\le C/\beta\)。
对每个整数 \(j\ge2\)，取固定小 \(\delta>0\)，
\[
 |g^{(j)}(t)|\le C_{j,\delta}
             \{g(t+\delta)+g(t-\delta)-2g(t)\}=O(1/\beta).
\]
因为 \(|u|^j\le C_{j,\delta}(2\cosh(\delta u)-2)\)，
每个实谱指数都满足此式。因而 \(h\) 的所有正阶导数一致有界，
逐阶紧性给单轴所有阶导数向 \(f\) 相应导数收敛。
交换两轴也成立。整个论证只在另一轴是整数时进行，可以沿任意反例子列核对一致性。
特别有
\[
         -\partial_x^2 f(x,y)=
                       4\kappa C_\tau\,\frac{y}{x^3}\arctan(y/x),
\]
给出 (55)。

**混合导数。** 在格坐标取中心 \((a+\tfrac12,b+\tfrac12)\)。
令 \(D_d\) 为两端在中心 \(\pm d\) 的一阶对称商，分母为 \(2d\)。
自 \(d=1/2\) 起逐次乘三，端点一直为整数。
记 \(h_N(a,b)=-\beta\log W(a,b)-c(a+b)+4\kappa C_\tau\log N\)。
在固定比例内，纯单轴三阶导数按格坐标至多 \(C/N^3\)。
因此单轴 \(D_d-D_{3d}\) 作用在 \(h_N\) 上至多 \(Cd^2/N^3\)。
另一轴对称商的一范数至多 \(1/d\)。拆成两项得到
\[
 |D_d^1 D_d^2 h_N-D_{3d}^1 D_{3d}^2 h_N|\le Cd/N^3 .
\]
加到 \(d\asymp\delta N\)，乘 \(N^2\) 后费用 \(O(\delta)\)。
末端按 (53) 换成 \(f\) 的有限差分，再令 \(\delta\downarrow0\)。
由 \(xy\,\partial_x\partial_y f=\kappa C_\tau (r\partial_r)^2\Psi(r)\) 得 (54)。
这里不需要两根长度有联合正谱，也没有把 \(o(1)\) 直接求两次差。

## 4　实能量方向的极限测度

用 \(a\) 作时间，固定 \(b\) 及全部周期。
记 \(\lambda_i,\lambda'_j\) 分别为普通与带荷转移的正本征值，
\(M_b\) 是长度 \(b\) 的直路矩阵乘法。对每个 \((i,j)\) 赋概率正比于
\[
       \lambda_i^{L_1-a}(\lambda'_j)^a
                         |\langle j,M_b i\rangle|^2 .
\]
这就是 (53) 的**裸矩形谱权**。若该轴取时间真空，只保留普通首向量。
定义实变量
\[
             u=N\{\log(\lambda_i/\lambda'_j)-c/\beta\}.
\]
有限圆不假定 \(u\ge0\)。若 \(\mu_N\) 为此变量的律，则有限正测度有弱收敛
\[
 \boxed{\quad
 \beta u^2\,d\mu_N(u)
       \ \longrightarrow\ 1_{u>0}e^{-xu}w_y(u)\,du,\qquad
 w_y(u)=2\kappa C_\tau y\int_0^u (u-v)^2\,\frac{\sin(yv)}{v}\,dv .
 \quad}                                                           \tag{56}
\]
对任意实 \(s>-x\)，还可乘 \(e^{-su}\) 取总质量。
这给出远离零的任一有界区间中，放大 \(\beta\) 倍的谱权，
右侧密度相应再除以 \(u^2\)。
对 \(u>0\)，\(w_y(u)\ge0\)，因为把正负半个正弦周期配对时
\((u-v)^2/v\) 递减。非平凡 \(\tau\) 时严格正。
在零点 \(w_y(u)\sim(2/3)\kappa C_\tau y^2u^3\)。

证明直接由 §3 的 \(g\) 得
\[
 \beta E_{\mu_N}(u^2 e^{-s u})
       =\frac{\beta g''(a/N+s)}{g(a/N)}
       \ \to\ -f_{xx}(x+s,y).
\]
取一正一负的 \(s\) 有界得紧性，稍扩区间保证逐个 \(s\) 的一致可积性。
而 \(\int_0^\infty e^{-tv}\sin(yv)\,dv/v=\arctan(y/t)\)，可对 \(y\) 求导核对。
卷积 \(u^2\) 的 Laplace 变换是 \(2/t^3\)。
所以 (56) 右侧有相同双边 Laplace 变换，唯一性给结论。亦可在零附近展开，
两侧指数矩有界使矩确定。

(56) 测量插入两根外荷后的能量差，且系数含直路的谱重叠。
在 \(\beta=O(\log(1/a_{\rm lat}))\) 的物理加细中，
\(N a_{\rm lat}\to0\)。它不能当作普通 Gauss 热迹的能窗计数。

