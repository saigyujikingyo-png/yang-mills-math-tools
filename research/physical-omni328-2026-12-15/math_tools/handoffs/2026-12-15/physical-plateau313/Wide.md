# 四边可变时的全零计重与 E6 审计

2026-12-30。同一四维基本表示 Wilson 历史的条件推导。保留 [A277.1–3、A277.9](../physical-peakrelay277/README.md) 和 [Noether376](Angle.md) 的实表、全 Gauss 迹、真平移、整数重数、共同四体积减法及原限序。下文只用普通矩形。未证明普通 S1、排除 A277.4 或建立指定相正隙。

**审计结论。** [ColdCheck384 E1–8](Exponential.md) 在这些前件下成立。下文把长边、两个旁观宽度和辅助热时的范围同时放宽。另给出 E5 的有限点证明及一个整盘共用的近似核。只需 \(O(\log h)\) 个短盒位置。即使外盘中高块不可逆，整盘估计仍成立。

## 1　四条边的可检验条件

用原峰单位，\(h=h_n,\ H=\log h\)。将四边按长短排为 \(S\ge v\ge w\ge r\)，从 \(v,w,r\) 中任选一根作热时 \(x\)，其余两根记为 \(y,z\)。写
\[
 \mathcal A(x,y,z)=xyz\,P_{\rm unit}(\infty,x,y,z),\qquad
 \Lambda=S\mathcal A(x,y,z),\qquad
 D=\frac wr(1+\log(v/w)),\quad L=2\log(S/v).
\]
固定 \(0<\nu<1,\ 0<\tau\le1\)。存在 \(c,\sigma>0\)，仅依赖这些固定量和同史上端。对充分晚且 \(H\) 充分大的层，若
\[
  \tau\le r\le2,\qquad D\le cH,\qquad L\le(1-\nu)H,
                 \qquad L+\Lambda\le (1+c)H,                 \tag{W1}
\]
则空间 \((S,y,z)\) 的真整数 \(P_i\) 与共同减法后的指数 \(\mu_i\) 满足
\[
 \boxed{\quad
   \#\{P_i=0,\ x|\mu_i|\le h^{-\sigma}\}
                        \ \ge\ h(1-h^{-\sigma}).
 \quad}                                                     \tag{W2}
\]
同一四边的三个热时选择均成立，各自读本截面。放宽到 \(r>2,\ \log r\le\sqrt h\) 仍成立，可缩小 \(c,\sigma\)。这是因为按 \(2^k\le r<2^{k+1}\) 换到第 \(n+k\) 层，各边除以 \(2^k\)，\(\Lambda,D,L,x\mu_i\) 和整数不变。[A277.2 前](../physical-peakrelay277/README.md) 给 \(h_{n+k}=h+O(k)=h+O(\sqrt h)\)。以下证明只用该层紧盒及换轴输入，不要求新层另有峰。将 W1 中的 \(c\) 减半，\(\nu\) 改为 \(\nu/2\) 用于新层即够。

* 固定 \(m\) 的原峰上 \(Ta_n=H+O_m(1),\ H/T\to1/m\)。取 \(x=y=z=1\)，W2 覆盖 \(S\in[(1-c/2)T,(1+c/2)T]\)，给 E1。\(S=T\) 时 \(Z(T,1)=2h+O_m(T)\)，所取窗原权至少 \(1/2-O_m(e^{-\sigma' T})\)。若 \(x,y,z\) 在一附近，逐轴凸及稍宽紧盒上端给一致 Lipschitz 界，故对固定 \(m\) 也有整块四边邻域。一般目标只断言计重下端。
* 在 \(y=z=1\) 上记 \(b=P_{\rm unit}(\infty,\infty,1,1)\)。[P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 给 \(\mathcal A(x,1,1)\le bx+(a_n-b)/x\) 于 \(x\ge1\)。取 \(x=S\) 时只需 \(1+\log S\le cH,\ bS^2+a_n-b\le(1+c)H\)。特别若 \(b=0\)，可到 \(S=h^{c/2}\)，窗宽 \(h^{-\sigma}/S\)。固定 \(m\) 且 \(b\to0\) 时，每个固定 \(S/T\ge1\) 也都可达。此时先取足够大的固定 \(x\)，再用 \(b\to0\) 使 W1 成立。归首后仍须加回 \(\mathcal A(S,1,1)=bS+O(1/S)\)。

## 2　把普通长方形的增长率保留到首指数

令 \(u\ge v\ge w\ge r\)，此节允许 \(r\) 在预定正紧段。用 \(f=Z-h\)，有
\[
 |f(u,v,w,r)|\le C(1+u/v)^2
          \exp\{u\mathcal A(v,w,r)+C (w/r)(1+\log(v/w))\}.   \tag{W3}
\]
先证明将平方改为某固定幂的版本。记 \(\lambda=u\mathcal A(v,w,r)\)，\(\Phi=e^{-\lambda}|f|\)。沿最长边取 \(f_j=f(ju/4,v,w,r),\ 1\le j\le4\)。由逐根正二差，
\[
 |f_4|\le 2|f_3|+|f_2|+
              e^{\lambda/4}(|f_3|+2|f_2|+|f_1|).
\]
每个子盒重排后，以新的最长边定义 \(\lambda_j,\Phi_j\)，故
\[
    \Phi\le 7\max_{1\le j\le3}
                     e^{\lambda_j-j\lambda/4}\Phi_j .          \tag{W4}
\]
若 \(t=ju/4\ge v\)，指数差为零。若 \(t<v\)，指数差为
\[
 tvwr\,[P_{\rm unit}(\infty,t,w,r)-P_{\rm unit}(\infty,v,w,r)]
 \le C(v/t)wr\le4Cwr.
\]
这里和下文用 P3 的 \(P_{\rm unit}(\infty,t,w,r)-P_{\rm unit}(\infty,\infty,w,r)\le C/t^2\)，由固定下端处的紧盒界及压强单调得到，统一于 \(w,r\) 的上端。

设 \(r\) 的预定上端为 \(A\)，到 \(u\le4A\) 即停，终端用 A277.2。每次被缩的边仍大于 \(A\)，故最短边始终为 \(r\)。每四步最大边至少缩至 \(3/4\)。在任一路径上，首次换序时最长边至多为原 \(4v\)，往后第三长边至多为原 \(w\) 和当前最大边的较小者。于是所有发生换序的步骤上，第三长边之和至多 \(Cw(1+\log(v/w))\)。全步数至多 \(C(1+\log(u/v)+\log(v/w)+\log(w/r))\)。将 W4 相乘，利用 \(r\le A\)，得到所述固定幂版本。

要把幂降到二，写 \(a=v/4,\ u=t+ka,\ v\le t<5v/4\)，令 \(g_j=f(t+ja,v,w,r)\)。\(g_0,g_1,g_2\) 用刚证的有界长宽比版本。\(k\ge2\) 时，
\[
 g_k=g_0+k(g_1-g_0)+\sum_{j=0}^{k-2}(k-1-j)\Delta^2g_j,\qquad
 0\le\Delta^2g_j\le e^{ja\mathcal A(v,w,r)}\Delta^2g_0 .
\]
这里 \(\Delta^2g_j=g_{j+2}-2g_{j+1}+g_j\)。最后一项至多用到 \(t+2a+(k-2)a=u\) 的首指数代价，系数和 \(O((1+k)^2)\)。\(k=0,1\) 直接用前一版本。即得 W3。此步把 [C5–6](Cold.md) 的二差法用于四条可变边，始终先减 \(h\)。

## 3　短盒计重和共同算子

令 \(\gamma=\nu/1000,\ b_0=\gamma/8\)，先允许 \(0<d<1/16\) 充分小，后文从统一算子界选定。取 \(c\) 比 \(d\nu\) 充分小。短盒为 \(t=S(1-2d+d\zeta)\)，实 \(|\zeta|\le1\)。令 \(p=\lceil H\rceil\)，读 \(x'=x(1+j/(2p)),\ j=0,1,2\)。此时
\[
 \log |Z(t,x',y,z)-h|
              \le L+(1-d)\Lambda+C D+C
              \le (1-\nu d/2)H .                              \tag{W5}
\]
确实变动后四条有序边各自都在旧值的固定倍率内，W3 中 \(D\) 至多放大固定倍率，\(L\) 至多增加常数。若 \(t\) 失去最长位置，重排使首指数代价比 \(t\mathcal A(x',y,z)\) 多至多 \(CD\)，由 W4 后同一 P3 比较，交换的两边之比有界。又因压强非增，后者至多 \((1-d)(1+1/p)\Lambda\)。最后用
\(L+(1-d)\Lambda=(1-d)(L+\Lambda)+dL\) 和 W1。

[O1](Odd.md) 的奇圈阶为 \(2p+1\)，取标量一，三轴取并。W5 的三迹给
\[
 \sum_{\{P_i\ne0\}\cup\{|x\mu_i|>e^{-10\gamma dH}\}}
                     e^{x\mu_i}\le h e^{-60\gamma dH}.          \tag{W6}
\]
非零整数只损失 \(O(p^4)\)，另一项用
\(|1-e^{x\mu_i/(2p)}|\ge C^{-1}p^{-1}e^{-10\gamma dH}\) 及同一正二差。O1 从相邻奇圈弧的 \(p,p,1\) 步边缘得 O3，再由奇圈交替和付平方因子，代 [T8](../../2026-12-14/physical-flataudit103/TRIANGLE.md) 吸收平方根后才到四次方。用原整步正核即可。O1 内的 Fourier 截断和有限群先固定，取原两限后先去群混叠，再去截断。与下文的角色模数分开。

对空间 \(((1+\xi)S,y,z)\)，固定任意有限群平凡行 \(P_i\equiv0\bmod Q\)。选正有理 \(N\) 使 \(H\le Nx\le2H\)，允许 \(N<1\)。[U3](Return.md) 的构造给共同算子 \(B(\xi)\)，非零实谱按重为 \(e^{\mu_i/N}\)，固定小盘内的全纯范数统一。核对变宽后唯一要改的增长率如下。若 \(u\in[S/2,2S]\)，由 P3，
\[
 x\mathcal A(u,y,z)\le (u/S)\Lambda+Cxyz/u
                            \le 2\Lambda+Cwr\le C H .
\]
故沿长边先去模，沿 \(l/N\) 热时间用首指数，有
\(|Z((1+\xi)S,l/N,y,z)|\le C_{\rm start} e^{C l}\)，其中 \(C_{\rm start}\) 是该层固定短时的上端。按 [Transfer §1–3](../physical-rootmarks308/Transfer.md)，每个有理插入另有可依赖分母的几何界。行列式经实径阶乘界和复几何界全纯延拓，有限群各行之积等于总行。只从总行取无零圆，半径与 \(C_{\rm start},Q\) 均无关。再用 [N1](Operator.md)，归一后盘内范数同样不含秩、根间距和这些常数。N1 的例外点可数不必离散，N2 的截尾分布导数 \(O(\epsilon^{a-p})\) 和 N3 的局部面积界处理趋零群。边界按副本号保重，反射后用范数连续及离零围道从几乎处处恢复每个实点。此处没有用 N4。实数形状沿同一实表取有理逼近，每批所需的有限分母先固定。

置 \(F(\zeta)=d^{-1}(I-B(-2d+d\zeta))\)，中心系数为 \(F_j\)。Cauchy 给 \(\|F_j\|\le C^j d^{j-1}\ (j\ge1)\)，盘余量统一于小 \(d\)。取
\(\varepsilon=e^{-5\gamma dH}\)，\(P_\zeta={\bf1}_{[-\varepsilon,\varepsilon]}(F(\zeta))\) 于实点。W6 的好根热权逐份为 \(1+O(e^{-10\gamma dH})\)，全部落入 \(P_\zeta\)。任何 \(F<b_0\) 的根有 \(x\mu>Nx\log(1-b_0d)\ge-4b_0dH\)，故其中坏根数至多 \(h e^{-59\gamma dH}\)。这给 E4 的两项，误差均至多 \(h\varepsilon\)。辅助零谱落在 \(1/d\)，不会混入。

## 4　只用有限读数，并让整盘共用同一个子空间

沿 E4–6 写 \(P=P_0,\ R={\bf1}_{[b_0,\infty)}(F_0),\ J=I-P-R\)，\(G\) 为压到 \(P+R\) 的算子。取固定 \(\rho\in(0,1)\)，使 \(|\zeta|\le\rho\) 上 \(\|F-F_0\|\le b_0/8\)。于是 \(C_R=RGR|_{R\mathscr H}\) 逆范数至多 \(2/b_0\)，Schur 补
\(\mathcal L=PGP-PGR C_R^{-1}RGP\) 范数有界。\(R=0\) 时省去逆项。每个小实点上将 \(\operatorname{Ran}P_\zeta\cap\ker J\) 投到 \(P\)。若 \(u=f+g\) 在该交中，\(f=Pu,\ g=Ru\)，则
\[
 \|g+C_R^{-1}RGPf\|\le(2/b_0)\varepsilon\|u\|,
 \qquad \|C_R^{-1}RGP\|\le1/4 .
\]
故 \(\|u\|\le2\|f\|\)，所得子空间余维至多 \(3h\varepsilon\)，其上 \(\|\mathcal L(\zeta)f\|\le C\varepsilon\|f\|\)。原稿取 Hilbert–Schmidt 范数后实径代价为 \(C\sqrt{h\varepsilon}\)，复盘为 \(C\sqrt h\)，两常数及一次正算子截断给 E5，无须选随点连续的投影。

也可取 \(a=\rho/8,\ M=\lfloor\gamma dH\rfloor\)，仅在 \([-a,a]\) 上取 \(M+1\) 个等距点及中心，交所有上述好子空间。余维至多 \(3(M+2)h\varepsilon\)。在 \(|\zeta|\le a\) 对 \(\mathcal L(\zeta)f\) 作 Lagrange 插值，基函数绝对值和至多
\(2^M M^M/M!\le(2e)^M\)，在 \(|w|=\rho\) 上以 Cauchy 余项付 \(C(2/7)^{M+1}\)。故对交中所有 \(f\) 有
\[
 \|\mathcal L_j f\|\le a^{-j} e^{-\beta d H}\|f\|,\qquad \beta>0 . \tag{W7}
\]
这一步只用有限个短盒的 E4。共同算子仍用同史解析输入。

对交中单位 \(f\)，写 \(Y=f-C_R^{-1}RGP f=\sum y_i\zeta^i\)。\(GY=\mathcal L f,\ y_0=f,\ y_{i>0}\in R\mathscr H\)。在小实段的二次型中，尾 \(Y_{\ge k}\) 与 \(GY\) 正交，两侧交叉项同时消失。取 \(\zeta^{2k}\) 系数，
\[
 b_0\|y_k\|^2\le\langle y_k,G_0y_k\rangle
    =\sum_{i,j<k}\langle y_i,G_{2k-i-j} y_j\rangle
                   -\langle f,\mathcal L_{2k}f\rangle .           \tag{W8}
\]
这里 \(i,j\ge0\)，右端双和中 \(G\) 的最小下标是二。对复 Hilbert 空间亦只沿实段比较系数。取 \(\alpha=1/8\)，选 \(d\) 充分小使 \(Cd/\alpha\le1/2,\ 4C^2d/\alpha^2\le b_0/2\)，且 E3 覆盖 \(|\zeta|\le3\)。再选 \(c\) 使 W5 成立。取 \(K=\lfloor\eta dH\rfloor\)，\(\eta>0\) 充分小。归纳假设 \(\|y_i\|\le\alpha^i\ (i<k)\) 下双和绝对值至多
\(\alpha^{2k}d^{-1}(\sum_{s\ge1}(Cd/\alpha)^s)^2\le b_0\alpha^{2k}/2\)，W7 付另一半直至 \(k=K\)。因此 \(\|y_k\|\le\alpha^k\)。

截断为 \(U(\zeta)f=Y_{\le K}(\zeta)\)。再将 \(JF(\zeta)U(\zeta)f\) **前 \(K+1\) 个系数全置零**，至多损失 \((K+1)\operatorname{rank}J\)。所得固定空间 \(E\subset P\mathscr H\) 有 \(\dim E\ge h(1-h^{-\sigma})\)。在整个复盘 \(|\zeta|\le3\)，\(PUf=f,\ \|U\|\le8/5\)，且
\[
 \|F(\zeta)U(\zeta)|_E\|\le
 e^{-\beta dH}\sum_{j=0}^K(3/a)^j+
 \frac1d\sum_{i=0}^K(3\alpha)^i
             \sum_{s\ge K+1-i}(3Cd)^s
 \le h^{-2\sigma}.                                               \tag{W9}
\]
前 \(K+1\) 项的压缩部分恰为 \(\mathcal L_j f\)。尾部只含 \(s\ge1\)，几何和至多 \(12C(3\alpha)^K\)。可先缩小 \(\eta\)，最后取 \(\sigma\) 足够小。W9 无须外盘上 \(C_R\) 可逆，也不逐点换核。

目标 \(t=S\) 对应 \(\zeta=2\)。此时 \(F\) 自伴，\(U\) 不缩范数，平方算子的谱投影给至少 \(\dim E\) 份 \(|F|\le h^{-2\sigma}\)。取对数仅付 \(2dNx\le4dH\)。先得平凡余类，目标 \(x|\mu|\le1\) 内根数有限，末了取 \(Q\) 大于其中所有整数坐标的绝对值即得 W2。每个目标和 \(Q\) 先固定做原前缀，常数及充分大下限对 \(Q\) 统一。W9 的共同向量只属于辅助算子，未识别不同截面或不同 \(Q\) 的物理本征向量。

## 5　极端反查

W7 的读数数量在只用采样 E4 和统一全纯算子界时有同阶下端。固定 \(d\in(0,1/16)\)，任取 \(1\le M=o(H)\) 个 \(\xi_j\in[-3d,-d]\)，用整数秩 \(h\) 的标量矩阵
\[
        B(\xi)=\left[1-\prod_{j=1}^M(\xi-\xi_j)^2\right]I_h .
\]
在 \(|\xi|\le1/4\) 上统一有界，实径正定。所有短盒样点的根都为一，可以把标记全取零。目标 \(\xi=0\) 处 \(x|\mu|=-xN\log B(0)\ge H d^{2M}\)，超过任一固定 \(\sigma>0\) 的 \(e^{-\sigma H}\) 窗。这里 \(B(0)\) 在对数中表示其标量值。该例未要求整条实段上的换轴热迹或原 Wilson 关系。

固定 \(v=w=r=1\) 时，W3 的平方代价有局部正谱障碍。取偶整数 \(h\) 和体积 \(V\)，令 \(Z_h(V)=h\cosh(V/\sqrt h)\)。任一轴作时间均有正整数重数 \(h/2,h/2\)，标记全零，固定紧盒上 \(|Z_h-h|\) 和二阶和有界。在 \(S=\sqrt h\) 上 \(\Lambda=1\)，两种 \(x\mu\) 为 \(\pm1\)，W2 失效。此例的四轴无穷压强为 \(1/\sqrt h\)，不满足 Wilson 共同减法和全史条件。它只说明单靠局部读数不能从 W1 删去长宽比限制。

复算运行 `python3 -IB wide.py`。只用标准库，核对 8,583 次 W4 排序及指数费用、504 组 W3 二差、270 组 W7 插值、128 个复 Hermitian 的 W8、234 组 W9 异常行恢复、96 组采样与 99 组体积反查。有限代数复算不验证物理前件或谱极限。
