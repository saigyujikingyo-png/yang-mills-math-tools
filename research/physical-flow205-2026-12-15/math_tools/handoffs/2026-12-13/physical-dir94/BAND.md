# 只在物理源的对数多个预解上检验一条有符号差

这一页将 [DIFFUSION](DIFFUSION.md) 的局部检验缩到实际读数生出的方向，给出随扩盒的显式误差余量。用完整原扩散 \(Y=\partial^*\partial\) 及四个法向的时间带平均，不加弧标记。与 [AVERAGE](AVERAGE.md) 一样只使用普通转移。这里不要求 \(G\) 连通。

## 1　待测量和结论

在 [LOCALIZE §1](LOCALIZE.md) 的单轴几何中取 \(w(t)=t(1-t)\)，长 \(L>0\)。记 \(P_z\) 为给定该带以外全部边、按真条件律重抽正权边的投影，\(\int_*\) 的总质量为 \(R/L\)，包括四法向平均。令
\[
       H_L=\int_* (1-P_z),\quad
       {\cal E}(F)=\langle F,YF\rangle,\quad
       d(F)=\left[\kappa\langle F,H_L F\rangle
                          -L^2 b_w{\cal E}(F)\right]_+ .            \tag{D69}
\]
正部在**全部**外框、位置和方向平均之后取。右端第一项也可用一份原样本及一次实际带内重抽之差的均方的一半测量，第二项为原扩散能量。两项都只对同一个 \(F\) 计算。

固定 \(\kappa>3/2\)，取 \(0<\gamma<5(\kappa-3/2)/L^2\)。取任意一列常数 \(q>0\) 趋于零。对每个 \(q\)，令
\[
 \sigma_q=(1+2q\gamma)^{-1},\qquad J_R=\lceil A_q\log R\rceil,
                       \qquad A_q>5/\log(1+2q\gamma) .
\]
本页的 \(J_R\) 只表示迭代步数。取真实规范不变、有共同固定支架宽度、\(|U|\le1\) 的原局部读数，令
\[
       f=(1-\tau_2)U,\qquad F_j=(1+qY)^{-j}f,\qquad 1\le j\le J_R .
\]
若沿无界原盒列、各盒任意深的细化有
\[
 \boxed{\quad
      R^4\limsup_a\max_{1\le j\le J_R} d(F_j)\longrightarrow0
              \quad\text{对每一所用 }q\text{ 和每个这样的读数列},\quad} \tag{D70}
\]
则
\[
                          \inf_\xi\Delta_\xi\ge\sqrt\gamma .        \tag{D71}
\]
各读数列允许依赖格、盒和原时间平移。证明实际只用 [低窗 (7)](../../2026-12-12/arc-pressure62/WINDOW.md) 可以给出的源列及规变平均。在只测较小的源类时，须先证它仍能见到每一支撑相的相应正窗。

(D70) 未假设任意有界 \(h\) 的下端。一个较强且完全局部的充分条件是
\[
 \epsilon_R=\limsup_a\frac{L}{R}\int_* E_b\sup_{|h|\le1}
        \left[\kappa\operatorname{Var}_b h-\langle h,B_z h\rangle_b\right]
                   =o(R^{-5}) .                                   \tag{D72}
\]
因为 \(|F_j|\le2\)，(D69) 至多收 \(4R\epsilon_R/L\) 的极限费用。(D72) 允许每个有限盒都有局部例外。它给 (D71) 对全部严格 \(\gamma\) 成立，故可取
\(\sqrt{5(\kappa-3/2)}/L\)。也可用 [WEIGHTS (D43)](WEIGHTS.md) 改进 \(\gamma\)。即使用相同 \(w\)，(D70) 仍只数与源有关的试探，无需给其它任何玻璃模或拓扑模付总重数。

## 2　从有符号差到真实曲率

取一份允许的光滑试探 \(\chi\)，使
\(\gamma<(\kappa b_\chi^2/b_w-3e_\chi/4)/(L^2 c_\chi)\)。
用 \(w\) 的 \(H^1_0\) 逼近即可。再在 (D28) 选固定充分小的 \(\epsilon>0\)，记
\(a_0=L^2b_w,\ b_0=(3/4+\epsilon)e_\chi/L^2\)。给任意满足 [LOCALIZE §1](LOCALIZE.md) 幅界的规范不变 \(F\)，令 \(X=\partial F\)，
\(G_z=\partial^*(\chi_z X)\)。因 \(G_z\) 是内边的带权散度，\(P_zG_z=0\)。即便乘子还依赖其它边，这也由仅在活动边积分分部成立。(D39) 和 Cauchy 给
\[
   \kappa b_\chi^2 {\cal E}(F)^2
         \le (a_0{\cal E}(F)+d(F))
                      [c_\chi\|YF\|^2+b_0{\cal E}(F)+o_a(1)] .
\]
由 \(e^2/(a_0e+d)\ge e/a_0-d/a_0^2\) 得
\[
       \boxed{\quad
       \gamma\|\partial F\|^2
           \le\|YF\|^2+C d(F)+o_a(1),\qquad
       C=\frac{\kappa b_\chi^2}{c_\chi a_0^2} .\quad}               \tag{D73}
\]
分母为零时直接使用结论。这里 \(o_a(1)\) 可依赖固定 \(R\)，\(C\) 对扩盒一致。

以 [CURVATURE (G71)](../physical-gauge93/CURVATURE.md) 的 \(B,C_{\rm rel}=B^{-1/2}{\cal R}_U B^{-1/2}\) 表有色比较算子与相对曲率，在此页加下标以区别常数。令 \(Z=B^{1/2}X\)，则 (D73) 等价于
\[
      \langle Z,(1+C_{\rm rel})Z\rangle
            \ge a^2\{\gamma\|X\|^2-C d(F)-o_a(1)\}.                \tag{D74}
\]
理由是 \(d_U^*X=0\)，且
\(\langle X,(W+d_Ud_U^*)X\rangle=a^2\|YF\|^2\)。
因此这份局部重抽差直接检验**指定梯度上的有符号抵消**。没有将相对曲率的全部 \(-1\) 邻域都当成了物理读数。能量接近零时 (D74) 也可能完全退化，必须另做第 4 节。

## 3　不要求有界逆，逐步压低源能量

设 \(e_j={\cal E}(F_j)\)。每个 \(j\ge1\) 有
\(\|YF_j\|_\infty\le4/q\)，因为 \(qYF_j=F_{j-1}-F_j\)，\(F_0=f\)。并有 \(e_1\le1/q\)。在 \(j\ge2\) 时直接由正谱展开，
\[
           e_{j-1}-e_j\ge 2q\|YF_j\|^2 .
\]
故 (D73) 给
\[
 e_j\le \sigma_q e_{j-1}+2q\sigma_q C d(F_j)+o_a(1),\qquad
 \limsup_a e_j\le q^{-1}\sigma_q^{j-1}
                   +(C/\gamma)\limsup_a\max_{l\le j} d(F_l).        \tag{D75}
\]
固定盒时迭代次数有限。只需在最后才取扩盒。

对该源列的 \(Y\) 谱测度，在 \([0,\infty]\) 取先细化后扩盒的任意弱极限 \(\nu\)，所用 \(q\) 共用同一细化。对固定 \(j\ge1\)，(D75) 给
\[
          \int x(1+qx)^{-2j}d\nu(x)
                                \le q^{-1}\sigma_q^{j-1}.
\]
因此 \(\nu((0,(\sqrt{1+2q\gamma}-1)/q))=0\)，否则一个紧子窗会违背大 \(j\) 上端。令所选 \(q\to0\)，得到 \(\nu((0,\gamma))=0\)。若只给一个固定 \(q\)，同法仅给平方阈值 \((\sqrt{1+2q\gamma}-1)/q\)。

## 4　零端和原场平移

取偶数个网点，间距接近 \(L/10\)，两相邻网段合起来总长小于 \(L/3\)。定义 \(D(F)\) 如 [AVERAGE §2](AVERAGE.md)，双段更新使用无标记的真开弧。每只双段弧被测度有固定正下界的时间法向开带严格包含，每只开带最多覆盖固定数量的双段弧。大区域重抽的条件方差大于小区域的。于是
\[
         D(F)^2\le C_L\langle F,H_L F\rangle
                    \le C_{L,\kappa}({\cal E}(F)+d(F)).           \tag{D76}
\]
此处不要求 \(F\) 自己只读片。置 \(F'=P_1 F\)，\(P_1\) 为奇点同时重抽，故 \(F'\) 只读偶片，\(\|F'-F\|_2\le D(F)\)。另有
\[
                      D(F')\le(1+\sqrt2)D(F).
\]
对偶点 \(i\)，把 \(P_1\) 分成与 \(Q_i\) 交换的远处投影及 \(E_{i-1}E_{i+1}\)。两邻投影对易，因此
\(\delta_i(F')\le\delta_i(F)+(\delta_{i-1}(F)^2+\delta_{i+1}(F)^2)^{1/2}\)。
奇点费用为零。取平方和即得。

于是对 \(|F|\le2\)，用 [AVERAGE (D51)](AVERAGE.md) 的 \(M=O_L(R)\) 形式，
\[
 \limsup_a\|F-\tau_2F\|_2^2
     \le C_{L,\kappa} R^2
              \big[\limsup_a({\cal E}(F)+d(F))\big]^{1/2}          \tag{D77}
\]
在右边括号不大于一时成立，较大时放大常数也成立。现在固定一个 \(q\)，以 \(F=F_{J_R}\) 代入。(D70)、(D75) 和步数选择使右边趋零。故
\[
          \limsup_R\limsup_a|\langle f,F_{J_R}\rangle|=0 .
\]
对 \(l\ge2\)，有
\[
   0\le\langle f,F_l-F_{l+1}\rangle
       =q\langle f,Y(1+qY)^{-l-1}f\rangle
       \le q e_{\lfloor(l+1)/2\rfloor}.
\]
从固定 \(k\ge2\) 加到 \(J_R-1\)，(D75) 中的余项至多累加 \(O(\log R)\) 次，故在两个极限后
\(\int (1+qx)^{-k}d\nu(x)\le C_q\sigma_q^{\lfloor k/2\rfloor-1}\)。
再令 \(k\to\infty\)，得 \(\nu(\{0\})=0\)。这一步避免将 \(1/R\) 一类趋零正根漏进联合极限。

最后 (D41)–(D42) 的回传只需对每个固定分隔先取细化再扩盒。[SPEED (11)](../physical-speed94/SPEED.md) 在每盒的上端对 \(R\) 一致，连续低切乘子在联合极限中的质量为零，照 (D17) 得 (D71)。逆否地，若低正窗存在，就不能让相应的有符号差全部达到 (D70)。这是一项原扩散方向的必要检验，没有在生产参数上验证其小量。
