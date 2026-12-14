# 静态计数差、三轴流量与极限压力支撑线

独立推导 [JOINT](JOINT.md) 后比对同轮 [FLUX](../physical-entropy91/FLUX.md)，后者在 \(b\to0\) 下给出更高门槛。
这里用 [AVERAGE](AVERAGE.md)、[ENTROPY 第 1 节](ENTROPY.md)、[WINDOW](WINDOW.md) 的计数截距恢复相同的正测度系统。
从而可在有稀疏压力尖峰时移用他们的分数权重，也可在普通配分的历来最大值处使用。
没有条件使那些尖峰自动变稀疏。

令
\[
 c_0=0.78245 .
\]
下列任一项足以给出每个指定支撑相的共同正隙。
\[
 \begin{array}{ll}
 b\to0,\quad &\displaystyle\liminf_{X\to\infty}
                \frac{I(X)}{1+\max_{0\le x\le X}F(x)}\le c_0,\\[4pt]
 \text{沿一列 }X\to\infty,\quad&
 \displaystyle I(X)\le(c_0+o(1))\log X,\qquad
          \int_0^X b\min(1,b)=o(\log X).
 \end{array}                                                      \tag{69}
\]
这里 \(I=\int b\)，\(F=\log Z\) 与前文相同。
由于 \(D(X)\le\max_{x\le X}F(x)+O(1)\) 在无共同隙且 \(b\to0\) 时成立，
第一项也适用于 [FRONTIER (R7)](../physical-superlinear90/FRONTIER.md) 的分母 \(D(X)\)。
其中应用 (R7) 时 \(D(X)\) 取该文用正压力定义的值。

## 1　空间位移控制有符号导数

仍用 (20) 或 [WINDOW](WINDOW.md) 的平均，设
\(Y=\max F\to\infty,\ I/Y\to c<\infty\)。
对所有有理空间比及其有理倍同时选择 (24)–(26) 的极限。
置
\[
 L=(e^{v_1},e^{v_2},e^{v_3}),\qquad
 R(\mathbf v,z)=D_L(e^z),\qquad z=\log E .
\]
沿单根空间轴 \(i\) 增加 \(h>0\)，有
\[
 R(\mathbf v,z-h)\le R(\mathbf v+h e_i,z)
                     \le R(\mathbf v,z+h),\qquad
 R(\mathbf v+h\mathbf1,z)=R(\mathbf v,z+h).                     \tag{70}
\]
这里先取 \(e^h\) 有理。前式上端用 (25) 在一根空间轴上比较，
下端先把另外两轴补齐再用 (24)，同 (27)。
后式直接由 (24)。
因 \(R\) 在 \(z\) 非减且局部有界，(70) 使作为 \(L^1_{\rm loc}(dz)\)
函数的 \(R\) 关于 \(\mathbf v\) 局部 Lipschitz。
确实长为 \(2|h|\) 的平移差在一个紧段的积分至多为 \(2|h|\)
乘稍大区间上的变差。由稠密延拓，(70) 以几乎处处以及右连续版本在全部实形状成立。
(28)、(36) 在实形状也成立。可先在正能紧窗用这个延拓，
再用 (22)、(36) 的可积尾界，界在紧形状上统一。

在 \((\mathbf v,z)\) 上作分布导数，得
\[
                  -R_z\le R_{v_i}\le R_z,\qquad
                      \sum_i R_{v_i}=R_z .
\]
这里 \(R_z\ge0\) 是正测度 \(d\mathbf v\,d_zR(\mathbf v,z)\)。
因而 \(R_{v_i}=g_iR_z,\ |g_i|\le1,\ \sum_i g_i=1\)。
按 (26)，再改到 \(E\) 变量，定义正开半轴上的正测度
\[
    dm_L(E)=\tfrac43 E\,d\mu_L(E),\qquad
           dm_{L,i}=(1-g_i)dm_L/2,\qquad \sum_i m_{L,i}=m_L .
\]
在此记号中 \(g_i\) 取 \((\mathbf v,\log E)\)。

## 2　由熵的截距得到一阶变换

令 \(J_*=4J/3\)，\(J\) 按 (30) 前的定义，\(D_i=L_i\partial_{L_i}\)。
对 (36) 在空间对数轴取分布导数，得到
\[
 D_iJ_*(t,L)-t\partial_t D_iJ_*(t,L)
      =\tfrac43+\int t^2 E e^{-tE}g_i\, dm_L(E).
\]
注意 (36) 核中的 \(dE=E\,dz\)，与 \(m_L\) 的一份 \(E\) 抵消。
这里可先取带紧支的核，空间导数只作用于 \(R\)；
放开能窗时，原式用 (36) 的上端，导数侧用 (28)。
将等式除以 \(-t^2\) 从 1 积到 \(t\)，得
\[
 \frac{D_iJ_*(t,L)-4/3}{t}-(D_iJ_*(1,L)-4/3)
   =\int(e^{-E}-e^{-tE})(2\,dm_{L,i}-dm_L).                       \tag{71}
\]
即 [FLUX (61)](../physical-entropy91/FLUX.md)。
初时对几乎所有形状成立，等号有可数稠密的热时长即可。
到任意正形状，用 (70) 对总测度在紧能窗的弱连续性取子列，
分量由 \(0\le m_{L,i}\le m_L\) 取模糊极限。差核在零端为 \(O(E)\)，
无穷端有指数尾，由 (22) 一致可控。因此每个目标形状均有一组三份测度对所有正 \(t\) 同时成立。
在等长的分量之间平均，总测度与所有等式不变。
此处没有对被删集分部积分，也不需要它只含有限多个连通分支。

## 3　核对形状程序所用的上端

令 \(y=4c/3-1,\ V=\prod_i L_i,\ f_L=J_*(1,L),\ k_L=\partial_t J_*(1,L)\)。
由 (28)、(29) 直接有 [SHAPES (55)](../physical-entropy91/SHAPES.md) 及
\(y\ge\int e^{-E}dm_{111}\)。
对任一空间形状，写 \(l=\min_i L_i\)。在 (28) 的一次导数版本中丢弃可能集中到零的热能，可得
\[
 \partial_t J_*(t,L)+\int e^{-tE}dm_L(E)\le (1+y)V/l^4.             \tag{72}
\]
逐项核对时，\(J_*-4G/3\) 提供的 \(2/(3t)\) 与
\(\frac43\int e^{-tE} E\,dE/(2E)\) 相消。真空项
\(Y^{-1}\int H e^{t a_L}\sum e^{-tw_i}a_L\)
先用 (21) 把归一配分替换为 \(H e^F\le1\)，误差 \(o(1)\)；
再用 \(a_L\le V l^{-4} b(x+\log l)\)。
对于 \(b\to0\) 的情形，平移只多固定端段。对稀疏假设，
在 \(E_X\) 中的固定平移仍在 \([0,X]\)，其积分至多 \(I\)。
这给 (72)。特别在 \(l=1\) 即得 (56) 第一项。
(31) 同样适用于删波峰平均，因 (52) 的扩大区间内 \(b=o(1)\)；
指数化余项为 \(O(\epsilon_X I/Y)=o(1)\)，而立方平移主项仍由 (23) 给出。
乘 \(4/3\) 得 (56) 第二项。将 (72) 用于另三根轴并用
\(\sum \ell_i\partial_i J_*=4\)，如 SHAPES 第 42 节得到 (56) 第三项。

因此可移用第二份权重，它不使用 SHAPES (57)。按 [独立复算](CERTIFICATE.md) 修正尾段起始次数并把 Poisson 展开中心移至 64。

    python3 -B verify_cap.py --recenter 64 ../physical-entropy91/shape_flux.json

本轮独立复算为 473 个原行，其中 440 个等式，311 项非零权，685341 个有限次数，
计入所有尾代价后压力系数严格大于 \(0.779348233872\)。本目录加入 90 个支撑线后再读旧权重，新增行的权重全为零。
再用下节 (73) 和 [新权重](cap.json)，按同一方法得到系数严格大于 \(0.782453869421\)。
与 \(c\le c_0\) 矛盾。第一项 (69) 反设时由 [伸盒 (21)](../physical-seed89/THREE.md) 得 \(Y\to\infty\)，
第二项则用 [WINDOW (51)](WINDOW.md)。该文前两节只用到首项为某个有限常数乘 \(\log X\)，具体的 0.7622 仅用于该文最后的 JOINT 反证。两种情形都可选 \(I/Y\to c\le c_0\) 的子列。

## 4　额外的极限支撑线

还可把 (71) 的 \(t\to\infty\) 端写成凸性约束。
定义
\[
 h(L)=\lim_{t\to\infty}J_*(t,L)/t
      =k_L+\int e^{-E}dm_L,\quad
 d_i(L)=D_iJ_*(1,L)-4/3+\int e^{-E}(2dm_{L,i}-dm_L).
\]
由 (55)、(71)，\(d_i(L)=\lim_{t\to\infty}D_iJ_*(t,L)/t\)，
极限用正开半轴的测度，不在零处添原子。
对每个 \(t\) 在第 \(i\) 根实际长度上用 \(J_*(t,L)/t\) 的凸性，再令 \(t\to\infty\)，得
\[
               h(L_1,\ldots,qL_i,\ldots)\ge h(L)+(q-1)d_i(L).
                                                                   \tag{73}
\]
由齐次性 \(h(aL)=h(L)/a\)，该支撑斜率也按同一倍率缩放。
不需 \(h\) 处处可微，也没有把 \(h\) 等同于未经热权平均的真实压强。

