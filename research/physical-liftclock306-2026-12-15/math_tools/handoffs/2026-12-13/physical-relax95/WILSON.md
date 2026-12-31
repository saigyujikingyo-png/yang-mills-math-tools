# 原作用上的固定角度扰动，不替换任何面

本页给 [NOISE (6)](NOISE.md) 的一个**原 Wilson 版本**。
观测对象为真片上的所有原始空间边，坐标是边本身。
它不依赖 [JET](../physical-infra94/JET.md) 或面势等价性。
与 [ERASURE](ERASURE.md) 的区别是，改动一根原边会同时改变相连各角的磁面报告，
可能完全抹去关于这根边的原始信息。

仍写 \(M=k n^3,\ d_0=6\dim G\)。任取
\(0<\alpha<1/(2(d_0+1))\)，存在与 \(a,R\) 无关的固定 \(\rho>0\)，
使每个顶点独立以概率 \(q_0=M^{-1+\alpha}\) 入选时，
存在同一个有界规范不变函数 \(F_W\) 满足
\[
 E_{X,A}\sup_{\substack{X'_e=X_e\ (e\notin{\cal E}(A))\\
                 q(X'_e X_e^{-1})\le\rho\ (\text{所有 }e)}}
                   |F_W(X')-r^W(X)|^2=o_R(1).                    \tag{33}
\]
入选集合 \(A\) 不向观察者公布，选定后角度和方向可依赖全场。
先固定 \(R\) 细化，\(\beta/\log M\) 有与 \(R\) 无关的有限上极限。
\(\rho\) 可以很小，但不须随格距趋零。
此处用 [TRANSFER §1](TRANSFER.md) 在原 Wilson 的 \(h=a\) 估计，
只须原正时热迹上端。

## 1　只改平滑核

沿用 [NOISE §3](NOISE.md) 的半边左右乘。
在 \(H=G^6\) 上取概率测度
\[
       d\lambda_\beta(g)=Z_\beta^{-1}
       e^{-L\beta Q(g)} dg,\qquad Q(g)=\sum_{i=1}^6q(g_i),
\]
\(L>24\) 为固定数，\(dg\) 为概率 Haar。
由指数图与紧性，对每个固定 \(L'>0\) 有
\(\int e^{-L'\beta Q(g)}dg\asymp_{L',G}\beta^{-d_0}\)。
取 \(p=M^{-1/2}\)，顶点独立用
\(\nu=(1-p)\delta_1+p\lambda_\beta\) 左右乘，输出的后验平均记 \(F_W\)。
因 \(q\) 为类函数，此平滑与逐点规范作用相容。

对给定激活集 \(A\)，逆变换的原场密度比至多
\(\exp(12\beta\sum_{v\in A}Q(g_v))\)，因为每半边至多接六面，
\(|s(g)-s(h)|\le2q(gh^{-1})\)。
平均后 \(L_A=d(\mu K_A)/d\mu\le C_0^{|A|}\)，\(C_0\) 独立于 \(\beta\)。
仍然只读局部。与 [NOISE (7)](NOISE.md) 相同，在积分 \(K_A L_D\)
时可删去所有 \(A\setminus D^+\) 的动作，故
\[
             E_\mu(E_A L_A)^2\le\exp(C M p^2)=O(1).
\]
不要求此二阶矩趋于一。两张端片未动，
\(E_W |r_*-r^W|^2\le C_R a\) 和 Cauchy 给
\(E_W|F_W-r^W|^2=O_R(\sqrt a)\)。
这里不把 \(E_A L_A\) 的上端用于固定激活集。

## 2　局部球内的任意赋值

固定真片 \(x\)，令 \(f(g)=r^W(gx)\)，对 \(\nu^M\)
作 [NOISE §3](NOISE.md) 的正交分解 \(f_U\)。
改变一个顶点的值 \(z\in H\) 使 \(Q(z)\le6\rho\)，在这一坐标上对应算子
\[
     (Th)(z)=\int[h(g z)-h(g)]\,d\nu(g).
\]
故
\[
     F_W(zx)-F_W(x)
             =\sum_{\varnothing\ne U\subset A}T^{\otimes U}f_U(z_U).
\]
允许的每次改边都可以指派给某个入选端点，
左乘或右乘的各元都有 \(q\le\rho\)。

令 \(\sigma_z\) 为以 \(z\) 为中心、边长 \(c/\beta\) 的指数方盒上的均匀坐标概率。
有统一界
\[
 \|Th\|_{L^2(d\sigma_z)}
     \le C p^{-1/2} e^{C_1\beta\rho}\,\|h\|_{L^2(d\nu)}.            \tag{34}
\]
事实上该盒上 \(\lambda_\beta\) 密度至少
\(c'\beta^{d_0}e^{-6L\beta\rho}\)，故
\(d\sigma_z/d\nu\le C p^{-1} e^{6L\beta\rho}\)。
这是 \(g=1\) 的原子项所需估计。对盒内 \(w\)，由
\(|Q(gw)-Q(g)|\le Q(w)\)，
\(\lambda_\beta\) 右乘 \(w\) 的密度相对原 \(\lambda_\beta\)
至多 \(C e^{6L\beta\rho}\)。再用 Jensen 即得 (34)。
张量化时各盒中心可各自选择，不必共用同一中心。

对 \(|U|=j\)，在 \(T^{\otimes U}f_U\) 中可以把 \(f_U\)
换成对 \(f\) 积去其余变量，因为 \(T\) 杀掉常数。
只复化一个块时各实 \(g z\) 的扰动大小在 \(c'/\beta\) 内，
统一的积分界与 [NOISE §4](NOISE.md) 相同，原 Wilson 因子甚至直接是指数。
故可在每个方盒用该页中心多项式核，
取次数 \(l=\lceil j(\log M)^2\rceil\)。
相对**方盒概率**的核范数至多 \((C(1+l))^{d_0/2}\)。
由 (34) 和逐块积分误差得
\[
 \sup_{Q(z_v)\le6\rho}|T^{\otimes U}f_U(z_U)|
 \le \left[(C(1+l))^{d_0/2}p^{-1/2}e^{C_1\beta\rho}\right]^j
             \|f_U\|_2+M^{-4j}.
\]
最后按 [NOISE §5](NOISE.md) 对 \(j\le2M^\alpha+1\) 求和。
几何串括号的上端为
\[
       M^{-1/4+\alpha(d_0+1)/2+o(1)} e^{C_1\beta\rho}.
\]
先取 \(\rho>0\) 充分小使该量趋零，得到 (33)。
不能把同一组隐藏随机位置上的大角度分成若干小步再直接迭代，
因为第一步后的场已经依赖那一组位置。

## 3　两布局可直接使用的上端

若两布局真场与同一份观察字可耦合到各自容许的扰动范围内，
各侧掩码与各自真场独立、分布如上，则按
[MAGNET (22)](MAGNET.md) 的交集论证，原 \(T_N^W\)
至多为耦合失败率加 \(o_R(1)\)。该上端的失败率仍需真正的跨布局估计。

