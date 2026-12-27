# 自旋二到任一紧支撑场词的逐能带定量传递

本节加强[原来的阈值传递](../../../../scalar/shear_gap_transfer.md)。即使自旋二一直有谱到零，稀薄程度也限制**每个固定原场词**。证明用 [CHARGE (60)–(62)](CHARGE.md) 的双旋度荷和两侧楔区的复 boost。没有给软能量态假定场的算子范数界。

## 1　定理

令 \(A\) 为任一固定紧支撑光滑 Wightman 场词或有限复线性组合，取自十月构造的共同标签和测试。对读者记
\[
 \nu_A(I)=\|\mathbf1_I(\mathsf H) A\Omega\|^2,\qquad
 S_N(h)=\int_{(0,\infty)}(1+\sqrt s/h)^{-N}d\sigma(s).
\]
\(\mathsf H\) 是时间生成元，\(s\) 是质量平方。以下 \(\nu_A\) 只在严格正能量取值，故无须另扣真空。固定 \(N\ge10\)、整数 \(k\ge2\)，存在与相和 \(h\) 无关的 \(C_{A,N,k}\)，使 \(0<h\le1\) 时
\[
 \boxed{\displaystyle
       \nu_A((h/2,h])\le C_{A,N,k}
              [\,h^{-6}S_N(h)\,]^{k/(k+1)}.}                    \tag{81}
\]
混合表满足同式。因 [U3](../../2026-12-12/physical-ward83/ULTRAVIOLET.md) 给 \(S_N(h)\gtrsim_N h^N\)，任给 \(\epsilon>0\) 可取足够大的 \(k\) 得
\[
 \boxed{\displaystyle
       \nu_A((h/2,h])\lesssim_{A,N,\epsilon} h^{-6-\epsilon} S_N(h).}  \tag{82}
\]
特别有以下推论。
\[
 \boxed{\displaystyle
 \int_{(0,1]} s^{-2-\alpha}d\sigma(s)<\infty,\quad\alpha>1
   \quad\Longrightarrow\quad
 \int_{(0,1]} E^{-b} d\nu_A(E)<\infty
                    \quad(0\le b<2\alpha-2).}                   \tag{83}
\]
若前提逐相一致有界，结论也逐相一致。若仅混合量有限，则只得混合估计及其几乎处处的推论。取 \(N>4+2\alpha\) 便有 \(S_N(h)\lesssim h^{4+2\alpha}\)，再逐二倍带求和即得。 \(\alpha>2\) 时所得指数可严格超过原 [Completed.light](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L52-L64) 的二次幂。

更局部地，任给 \(\epsilon>0,\ 0<\delta<1,\ D>0\)，有
\[
     \nu_A((h/2,h])\lesssim h^{-6-\epsilon}
                 \sigma((0,h^{2-2\delta}])+ h^{D} .              \tag{84}
\]
在剩余质量区间，\(S_N\) 的核由 \(h^{\delta(N-10)}\) 乘 \(S_{10}\) 的核控制，故只须选足够大的固定 \(N\)。这条估计不涉及渐近幂律，也不限于应力标签。

## 2　将时间荷转成空间荷

先取公共域上对称的 \(A\)。一般情形分成两个对称组合再用三角不等式。设 \(h=R^{-1},\ R\ge1\)，有局域近词支撑在 \(|t|,|\mathbf x|\le R/5\) 内，远词支撑在 \((0,\mp30R,0,0)\) 附近的固定有界区域。取 [CHARGE (60)](CHARGE.md) 的时间荷，以 \(f_R=R^{-1}f(\cdot/R)\)，其中 \(f\) 为实光滑积分一，支撑于 \((-1,1)\)。空间平台取半径 \(4R\)，到 \(5R\) 外为零。以第一轴上的快度 \(\pm\log 2\) 作两次实 boost，各自得到一个荷。

两次的 \(\cosh,\ |\sinh|\) 分别为 \(5/4,3/4\)，故任一点上 \(\max\{|t|,|\mathbf x|\}\) 在两次变换及逆变换下至多增大为两倍。近词逆变换后仍在 \(2R/5\) 内，满足 Ward 的平台条件。变换后的荷都支撑于 \(10R\) 内，与远词在充分大 \(R\) 上类空。由协变性，两个交换子实施的生成元为 \((5/4)\mathsf H\pm(3/4)P_1\)，允许同一空间约定换号。因此将两个荷作差再除 \(3/2\) 得 \(Q_R\)，在上述近词上实施空间平移。由实 boost 酉性和 (62)，
\[
            \|Q_R\Omega\|\lesssim_N R^2\sqrt{S_N(1/R)}.          \tag{85}
\]
这里的 \(Q_R\) 专指空间组合。每次 Ward 先对固定的 \(R\) 和单个平移词使用。

## 3　两边楔内的正配对

令 \(V(z)=e^{izK}\) 为沿第一轴 boost，取 \(\Lambda(i\pi/2)e_1=i e_0\) 的符号。\(P_1\) 为相应空间动量。以 \(\chi=\pm1\) 分别表示右、左楔。取固定 \(b>0\) 足够大，把 \(A\) 平移到 \(\chi b e_1\)，得支撑紧含相应楔的 \(A_\chi\)，写
\[
        v=A\Omega,\quad v_\chi=U(\chi b e_1)v,\qquad
        u_\chi=V(\chi i\pi/2)v_\chi .
\]
采用 [Bisognano–Wichmann 定理 1(d) 和引理 7](https://denebola.if.usp.br/~jbarata/leituras-recomendadas/BisognanoWichmann-02-DualityConditionQuantumFields_303_1_online.pdf#page=9) 的场多项式版本，两个楔均有
\[
     V(\chi i\pi)v_\chi=J A_\chi\Omega=D_\chi\Omega,\qquad
                         D_\chi=J A_\chi J .
\]
场均为玻色型。可在同时含 \(A,T\) 和伴随的有限等级族生成的真空循环子空间上应用该定理，理由见[原阈值传递](../../../../scalar/shear_gap_transfer.md)。\(D_\chi\) 是对面楔内的紧支撑对称场词。其各固定阶真空矩由反酉性等于 \(A_\chi\) 的相应矩。几何反射只改变固定支撑，所以所有相可用同一几何常数。此处不需要任一多项式的自伴闭包生成局域酉群。

固定 \(a=1/40\)，选偶实非负光滑概率密度 \(g\) 支撑于 \((-a,a)\)，令
\[
  G(z)=\int g(y)\cosh(yz)\,dy .
\]
以 \(A_{\chi,R}\) 表示把 \(A_\chi\) 平移
\(R y e_0+\chi R(2a+z)e_1\)，再按实密度 \(g(y)g^{(2J)}(z)\,dy\,dz\) 平均。整数 \(J\) 可任取，稍后固定。所有平移仍在相应楔内，且在充分大 \(R\) 后都落在第 2 节近区。实密度有有限总变差，与 \(R\) 无关。把 \(D_\chi\) 再平移 \(-\chi x e_1\)，取 \(x=30R\)，即在远区。

与原阈值证明一样，实平移向量 \(q\) 在该楔中时，
\[
        V(\chi i\pi/2)U(q)v_\chi
           =U(\Lambda(\chi i\pi/2)q)u_\chi .
\]
确实沿带内 \(\Lambda(t+\chi i\theta)q\) 的虚部朝未来，复平移为收缩。用实边界唯一性再连续到 \(\pi/2\)。对平均中每项使用它并对 \(z\) 分部积分，得到
\[
 V(\chi i\pi/2) A_{\chi,R}\Omega
       = e^{-2aR\mathsf H}(R\mathsf H)^{2J}
              G(R\mathsf H)G(RP_1)\,u_\chi .
\]
平均可按向量及其复 boost 一起作 Riemann 和并用闭性。因 \(\mathsf H\ge |P_1|\) 及支撑严格在 \((-a,a)\) 内，乘子在正谱锥上有界。把远词与近平移词的空间分离量 \(x\) 求导，取绝对值即为
\[
 \left\langle u_\chi,\mathsf H e^{-(x+2aR)\mathsf H}
           (R\mathsf H)^{2J} G(R\mathsf H)G(RP_1)\,u_\chi\right\rangle .
\]
这是由 \(V(\chi i\pi)=V(\chi i\pi/2)^2\) 和同一复平移式得到。乘子非负，\(G\ge1\) 在实轴成立，故上式至少为
\[
        c_J R^{-1}\|\mathbf1_{(1/(2R),1/R]}(\mathsf H)u_\chi\|^2 .
                                                                    \tag{86}
\]
这就是取偶次空间导数的用途。它在复 boost 后读到能量的偶次幂，从而即使 \(P_1\) 在谱上很小，仍有全能带的下界。

## 4　实时间端的估计只付相邻能带代价

记 \(h_j=2^{-j}\)，\(j\in\mathbb Z\)，并置
\[
 a_j=\nu_A((h_j/2,h_j]),\quad
 u_{\chi,j}=\|\mathbf1_{(h_j/2,h_j]}(\mathsf H)u_\chi\|^2,\quad
 \mathcal A_j=\sum_{\ell\in\mathbb Z}2^{-M|\ell-j|}a_\ell .
\]
\(M\) 为可选的固定大正数。先取 \(4J\ge M\)，再取 \(R=2^j\)。在实平移端，同一平均乘子的模为
\[
          |\widehat g(R\mathsf H)|\, (R|P_1|)^{2J}
                                 |\widehat g(RP_1)| .
\]
故 \(\|A_{\chi,R}\Omega\|^2\lesssim_M\mathcal A_j\)，在低端用 \(4J\) 次幂及 \(|P_1|\le\mathsf H\)，在高端用时间因子的迅速衰减。真空项自动为零。

写 \(D\) 为移远后的 \(D_\chi\)。对各个近平移词 \(B\)，类空交换给
\[
     \|D^k B\Omega\|^2
       \le \|D^{2k}\Omega\|\,\|B^2\Omega\|
       =\|A^{2k}\Omega\|\,\|A^2\Omega\| .
\]
用总变差平均，再用 [CHARGE (64)](CHARGE.md) 同样的相邻阶对数凸性，得
\[
      \|D A_{\chi,R}\Omega\|\lesssim_{A,k,M}\mathcal A_j^\gamma,
               \qquad \gamma=(1-1/k)/2 .
\]
右端只用固定词的矩界，故逐相一致。可先在有限 Riemann 和上用全部估计，再以 Wightman 分布连续性通过平均极限。将 (86) 的导数写为与 \([Q_R,A_{\chi,R}]\Omega\) 的配对，远词分别与两者交换，故绝对值至多 \(2\|Q_R\Omega\|\|D A_{\chi,R}\Omega\|\)。由 (85) 得
\[
         u_{\chi,j}\lesssim W_j\mathcal A_j^\gamma,\qquad
         W_j=2^{3j}\sqrt{S_N(2^{-j})} .                           \tag{87}
\]
该式适用于充分大 \(j\)，对两种楔方向均成立。

## 5　将两侧复 boost 拼回原词

低能投影不能直接与 boost 交换。取 \(P_j=\mathbf1_{(h_j/2,h_j]}(\mathsf H)\)。在 \(\chi\Im z\in[0,\pi/2]\) 定义
\[
       F_j(z)=P_j U(-\Lambda(z)\chi b e_1)V(z)v_\chi .
\]
这里将 \(P_j U(\cdot)\) 一起作能带上的有界复平移，范数至多 \(\exp(C b h_j \cosh(\Re z))\)。两侧均在内部全纯，在公共实边界连续且恰为 \(P_j V(t)v\)。由 Morera 可拼成一条带上的向量全纯函数。又 \(\|V(t+i\theta)v_\chi\|\) 在相应半带一致有界，因为 \(V(\chi i\pi)v_\chi\) 与 \(v_\chi\) 等范，谱演算和 Hölder 足够。

取 \(T_j=\tfrac12\log(1/h_j)\)。只在有限矩形 \(|\Re z|\le T_j,\ |\Im z|\le\pi/2\) 上对 \(e^{-z^2}F_j(z)\) 用最大模。此处上述复平移范数一致有界。竖边的范数平方至多 \(C e^{-2T_j^2}\)。横边 \(z=t+\chi i\pi/2\) 上，\(\|P_j V(t)u_\chi\|\) 由能量窗 \((h_j e^{-|t|}/2,h_j e^{|t|}]\) 中的 \(u_\chi\) 范数控制，这是前锥与实 boost 协变性。于是对充分大 \(j\)，
\[
 a_j\lesssim e^{-2T_j^2}+
    \sum_{p=0}^{\lfloor T_j\rfloor} e^{-2p^2}
       \sum_{\chi=\pm1}\ \sum_{|\ell-j|\le 3+2p} u_{\chi,\ell}.    \tag{88}
\]
因 \(1/\log 2<2\)，这里的整数窗足够大。最小的 \(\ell\) 随 \(j\to\infty\) 趋于无穷，故各项均可用 (87)。这个矩形论证避开了无限带竖端可能的双指数增长。

## 6　闭合估计

令 \(B_j=\sup_{\ell\in\mathbb Z}2^{-m|\ell-j|} a_\ell\)，其中
\(m>N+10,\ M>m\)。有
\[
 \mathcal A_\ell\lesssim B_\ell,\qquad
 B_\ell\le2^{m|\ell-j|}B_j,\qquad
 W_\ell\le2^{L|\ell-j|}W_j,\quad L=\max(3,N/2-3).
\]
最后一式是对 \(S_N\) 的核逐点比较。代入 (87)、(88)，因高斯权可和且 \(e^{-2T_j^2}=O(2^{-Nj})\)，得到
\[
                  a_j\lesssim W_j B_j^\gamma+2^{-Nj}
\]
对充分大的 \(j\) 成立。在其余 \(j\) 上 \(a_j\) 由固定词范数统一控制。对各 \(\ell\) 的不等式乘 \(2^{-m|\ell-j|}\) 取上确界。因 \(m(1-\gamma)>L\)，得到
\[
         B_j\lesssim W_j B_j^\gamma+2^{-Nj},
       \qquad B_j\lesssim W_j^{1/(1-\gamma)}+2^{-Nj}\quad(j\ge0).
\]
由 (U3) 有 \(S_N(h)\gtrsim_N h^N\)，只须在某个共同固定有限质量窗取正量。故末项可吸收，且 \(1/(1-\gamma)=2k/(k+1)\)。这就是二倍带上的 (81)。任意 \(h\) 由相邻两带和 \(S_N\) 的倍数比较得到。最后用 \(x^{k/(k+1)}\) 的凹性对逐相结果积分，得到混合表的同一估计。

(81) 中常数依赖原固定场词、\(k\) 和滤子阶。未证明它们在任意一列越来越精细的软态制备词上一致，亦未证明 \(d\sigma\) 低质量窗本身为空。因此不能由 (81) 单独推出整个表的共同正质量隙。

