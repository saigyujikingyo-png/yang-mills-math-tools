# 长宽同阶矩形在周长项之后的精度

设原四周期都至少 \(C_G\beta\)，常数如 [FOREST §2](FOREST.md)，也允许时间真空。
固定 \(0<\alpha<1/3\)。本页给出第一版的证明，
[WINDOW (49)](WINDOW.md) 把增长条件放宽到 \(R^3\log^{3/2}(2+R)=o(\beta)\)。
\(w\) 是同一取向的 \(a\times b\) 面指示，\(R=\max(a,b)\)，
\(J=d^*w\) 是有向边界流，\(G=G_4\)。任一固定不可约酉表示 \(\tau\) 的 Wilson 矩形有
\[
 \boxed{\quad
     -\beta\log W(a,b)=\frac{C_\tau}{2}\langle J,G*J\rangle+o(1),
                       \qquad R\le\beta^\alpha.\quad}                 \tag{36}
\]
\(R\to\infty\) 时不需短边与长边同阶。
\(W\) 用归一实迹，矩形正谱保证期望非负。
这是总误差 \(o(1)\)，可以在消掉周长与角项的组合里使用。
以下给 \(R\to\infty\) 的证明。固定边长也可直接用
[第 69 轮固定模板](../../2026-12-12/variance69/CASIMIR.md)。

## 1　用真得分算二矩

先在 \(R\le C_*\beta^{1/3}\) 下估计，最后用 \(R\le\beta^\alpha\)。
根取在环的一角，令
\[
 X_v=\epsilon^{-1}\langle v,U-I\rangle,\quad
 \eta=d^*(g_M*w)=g_M*J,\quad
 Y_v=D_{\epsilon\eta Fv}^*1,\qquad v\in\mathfrak g,\ |v|=1 .
\]
\(U\) 为有向环积，\(M=\lceil KR\rceil\)，固定 \(K\ge16\)，
\(g_M\) 用 [BILINEAR (27)](BILINEAR.md)，
\(F\) 取 [FRAME](FRAME.md) 的大盒标架，根相同，半径 \(H\in[8M,16M]\) 的二幂。
下文 \(O_K\) 允许依赖 \(C_*\)。所有测试支撑最终都嵌在原格。
记 \(\mathcal E=\langle J,G*J\rangle\)，则
\[
 \langle J,\eta\rangle=\mathcal E\le CR,\quad
 \|\eta\|_\infty\le C,\quad
 \|\eta\|_2\le CR,\quad
 \left|\|d\eta\|_2^2-\mathcal E\right|\le C/K^3 .                 \tag{37}
\]
前两项沿直段求和 \(C(1+|u|)^{-2}\) 即可。
到距支持环 \(O(R)\) 内，一条直段的卷积至多 \(C/(1+\text{到该直线的距离})\)，
余三维求平方和给 \(O(R^2)\)。更远用 \(J=d^*w\) 把一次差移到核上，
得 \(CR^2(1+|u|)^{-3}\)，同样给 \(O(R^2)\)。
因 \(d^*\eta=0\)，\(d^*d\eta=J-r_M*J\)，且
\(\|r_M*J\|_2\le C R^2/M^3\)，最后一式随即成立。

分部积分给
\[
 \begin{split}
 EX_vY_v&=\mathcal E+O_K(\epsilon R^{3/2}),\\
 EY_v^2&=\|d\eta\|_2^2+
                O_K(\epsilon R^{3/2}+\epsilon^2 R^3).              \tag{38}
 \end{split}
\]
第一行把环上每一次导数搬回角点。环前缀和标架组合与单位阵的
\(L^2\) 差至多 \(C_K\epsilon\sqrt R\)，由 (22) 和矩形二矩。
剩余 \(U\) 本身也可按同一费用换成单位阵。
用 \(\sum_{e\subset\partial w}|\eta_e|\le CR\) 即得。
此论证还给导数本身的 \(L^1\) 误差。

第二行用 [带符号等式 (35)](BILINEAR.md)。
\(\sum E|\nabla(\epsilon\eta Fv)|^2\le C\epsilon^2 H\|\eta\|_2^2\)，
联络与 Ricci 项同样可付。沿面平行搬回的四个速度去掉共同的 \(\epsilon\)
后为 \(\pm\eta_e(F_x v+D_e)\)，其中 \(x\) 是面起点，\(\|D_e\|_p\le C_p\epsilon\)。
求 Hessian 时，四速度之和的负平方实迹在单位元给
\((d\eta)^2|F_xv|^2\)，替换 \(D_e\) 的总误差
\(O(\epsilon\|d\eta\|_2\|\eta\|_2+\epsilon^2\|\eta\|_2^2)\)。
乘面矩阵后平方项只多二阶误差，因为该平方 Hermitian。
有序括号在共同颜色 \(F_xv\) 上为零，偏差再乘面弦距，故总费用
\(O(\epsilon^2\|\eta\|_2^2)\)。最后
\(1-E|F_xv|^2\le C\epsilon^2 H\)。合起来即得 (38)。

只要
\[
 \limsup_{\beta\to\infty}\|X_v-Y_v\|_2\le C/K^2
                        \quad\text{于 } R\le\beta^\alpha,              \tag{39}
\]
则 \(E X_v^2=2EX_vY_v-EY_v^2+E|X_v-Y_v|^2\)，
以 (37)–(38) 先取极限再令 \(K\to\infty\) 得 \(E X_v^2=\mathcal E+o(1)\)。
这里把残差**平方**以后才作比较，避免额外损失一个 \(\sqrt R\)。

## 2　分解残差

先用 (30)–(32) 的大盒版本。写
\[
 b'=d(g_M*w),\quad r=r_M*w,\qquad
       w=d\eta+d^*b'+r.
\]
因此 \(X_v-Y_v\) 分成以下四组。

1. \(X_v-\langle w,B^v\rangle\)。按 [FOREST §3](FOREST.md) 的小面次序写
   \(U=\prod_{i=1}^{ab}P_i\)，\(P_i=L_i U_{p_i}L_i^{-1}\)，
   \(L_i\) 是根沿第一轴走到相应排、再沿第二轴走到小面起点的路。
   \(U_{<i}=P_1\cdots P_{i-1}\) 是有界段数的轴折线环积，
   因整排相乘是两条直路的相对积，整排之间再相消，末尾只余一段未满的排。
   可先定时间轴和面取向使乘积如此，反向可对整环取逆。
   用 \(U-I=\sum_i U_{<i}(P_i-I)\) 得
   \[
   X_v-\langle w,B^v\rangle
       =\epsilon\sum_{p_i\in w}\langle A_{p_i},\xi_{p_i}\rangle
                    +O_{L^2,K}(\epsilon^2 R^3),                    \tag{40}
   \]
   \(A_{p_i}\) 是 [FRAME (26)](FRAME.md) 取
   \(P=L_i^{-1},U=U_{<i}\) 的第二类。
   确实 \(P_i-I-\pi P_i\) 在 \(U_{<i}=I\) 时与 \(v\) 正交，
   每项余量在除以 \(\epsilon\) 后由
   \(C\epsilon^{-1}|U_{<i}-I||P_i-I|^2\) 控制。
   用 (7) 和单面矩，逐项至多 \(C\epsilon^2 R\)。
2. \(\langle d\eta,B^v\rangle-Y_v\) 和 \(\langle b',d B^v\rangle\)。
   由 (30)–(31)，都是 \(\epsilon\sum c_p\langle A_p,\xi_p\rangle\) 的第一类，
   另付 \(O_{L^2,K}(\epsilon^2 R^3)\)。系数由有界邻域的 \(|\eta|,|b'|\) 控制。
   在面所在二维平面法向坐标为 \(z_\perp\) 处，两者至多
   \(C(1+|z_\perp|)^{-1}\)，因核梯度按距离负三次衰减。
   故
   \[
     \|c\|_1\le C_K R^3,\quad \|c\|_2\le C_K R\sqrt{\log(2R)},\quad
     \|c\|_{3/2}\le C_K R^{5/3}.                                   \tag{41}
   \]
3. \(\langle r,B^v\rangle\) 先换成 [FOREST (5)](FOREST.md) 指定的坐标路。
   这项用 [SHARP (48)](SHARP.md)，上端是 \(C/K^2\) 加一项
   在 §3 和第 4 组一起计算的误差，首项常数 \(C\) 与 \(K\) 无关。
4. 上一步的换路差是 \(\epsilon\) 乘第二类，\(U=I\)，
   \(\|r\|_1\le CR^2,\ \|r\|_2\le C/K^2\)。

在第 1 组中若 \(c=1_w\)，
\[
                   \|k_s*|c|\|_2\le C R\sqrt{\log(2s)}.            \tag{42}
\]
给定法向坐标 \(z_\perp\)，将核在余下两个坐标作一范数求和，
至多 \(C(1+|z_\perp|)^{-1}\)，在面平面用 Young 后再求法向平方和即得。

## 3　先取一个较粗的余量，改进矩形高矩

此节只要求 \(\epsilon R^{3/2}\le C_*\)。对任一固定 \(\delta>0\)，有
\[
                  \|X_v-Y_v\|_2\le C_{K,\delta} R^\delta .          \tag{43}
\]
第 2 组用 (33)，\(s\asymp R^{3/4}\)，(29) 取任意小幂 \(\nu>0\)。
乘回 \(\epsilon\) 后得
\[
 C_{K,\nu}\epsilon
  \left[R^{11/8}\sqrt{\log(2R)}
          +R^3\{R^{-3/2}+\epsilon R^\nu\}\right].
\]
第 1、4 组用 (34)，第 3 组除 \(C/K^2\) 外用 (48)，\(s\asymp\sqrt R\)，(28) 第一行，
\(p_0\) 足够接近二使 \(1-\theta_{p_0}\le1/2+\nu\)。
用 (42)，第 4 组还可直接用 \(\|k_s\|_1\|r\|_2\le C_K\sqrt R\)。
合计至多
\[
 C_{K,\nu}\epsilon\left[
 R^{3/2}\sqrt{\log(2R)}
       + R^{5/2+\nu}\{R^{-1}+\epsilon\sqrt R\}\right].
\]
其余项有界，所以 (43) 成立。
若 \(R\le\beta^\alpha,\ \alpha<1/3\)，则 \(\epsilon R^{3/2}\le R^{-(1/\alpha-3)/2}\)。
取小于该正幂的一半的 \(\nu\)，除 \(C/K^2\) 外的各项均趋零，证明 (39)。

**高矩增强。** 取固定 \(K=16\)，对所有矩形有
\[
           \|U-I\|_{5/2}\le C\epsilon\sqrt R
                        \quad(R\le C_*\beta^{1/3}).                 \tag{44}
\]
对 \(\varphi(t)=\operatorname{sgn}(t)|t|^{3/2}\)，用 \(Y_v\) 分部，
\[
 E|X_v|^{5/2}\le
 C R E|X_v|^{1/2}+\|X_v-Y_v\|_2\|X_v\|_3^{3/2}.
\]
因为 \(|D_{\epsilon\eta Fv}X_v|\le CR\) 逐场成立。第一项由矩形二矩至多
\(C R^{5/4}\)。由 (6) 与二矩插值，对每个有限 \(q>2\) 和任意 \(\nu>0\)，
\(\|\epsilon^{-1}(U-I)\|_q\le C_{q,\nu}R^{1-1/q+\nu}\)。
故第二项由 (43) 至多 \(C R^{1+\delta+3\nu/2}\)，取足够小的 \(\delta,\nu\)。
于是 \(\pi U\) 有 (44) 的上端。
非切向部分除以 \(\epsilon\) 后在 \(L^{5/2}\) 至多
\(C_\nu\epsilon R^{8/5+2\nu}\le C\sqrt R\)，由刚才 \(q=5\) 的界。
这证明 (44)，包括任意短边。所有常数均允许 \(C_*\) 为固定大数。
因此 (22)、(26) 在 \(p=5/2\) 也可取 \(\theta_{5/2}=1/2\)，照原几何求和即可。

(44) 本身可用到 \(R=O(\beta^{1/3})\)。这不消除 (39) 对 \(\alpha<1/3\) 的要求。

## 4　任意固定表示的归一化

由 (44) 与 (6) 的任意高矩插值，
\(E|U-I|^4\le C\epsilon^4 R^{23/8}\)。这里可用任何严格介于
\(11/4\) 和 \(3\) 之间的幂。局部取 \(U=e^A\)，
\(\pi U=A+O(|A|^3)\)，实迹的奇次项为零。由紧性与忠实嵌入，全群有
\[
  2(1-\operatorname{ReTr}_0\tau(U))
        =|d\tau(\pi U)|^2 + O_\tau(|U-I|^4).
\]
所以四阶余量乘 \(\beta\) 后趋零。
对 \(\mathfrak g\) 上二次型 \(|d\tau(v)|^2\) 取正交对角基，
按 §1 逐色相加，权和恰为 \(C_\tau\)。于是
\(2\beta(1-W)=C_\tau\mathcal E+o(1)\)。
对数替换再付 \(O(R^2/\beta)=o(1)\)，得到 (36)。

