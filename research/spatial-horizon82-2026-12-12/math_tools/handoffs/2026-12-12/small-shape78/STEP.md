# 从全边电步得到真 \(H\) 核

用 [JACOBIAN (1308)–(1314)](JACOBIAN.md) 的标准标架和内域。令
\[
 \begin{split}
 z_{K,h}&=\int_K \exp[-|U-I|^2/(2h^2)]\,dU,\qquad K=G,H,\\
 B_{K,h}(A,B)&=z_{K,h}^{-E}
   \exp[-(\|A-B\|_{\rm chord}^2+S(A)+S(B))/(2h^2)],\\
 k_{h,r}(v)&=(2\pi h^2)^{-r/2}\exp(-|v|^2/(2h^2)).
 \end{split}                                                       \tag{1315}
\]
表示、实迹分母和 \(h\) 在 \(H\) 上均按限制取。\(dU\) 是各自的概率 Haar。写
\(B^<_{G,h}=B_{G,h}1_{\operatorname{dist}(X,Y)\le\delta}\)，
这里 \(\operatorname{dist}\) 是乘积测地距。

## 1　近电步的三个正交分量

在 (1314) 中给定 \(X_0=e^p A,\ Y_0=e^q B\)，并设
\(\operatorname{dist}(X_0,g(l)\cdot Y_0)\le\delta\)。
由 (1307) 对 \(\mathscr L^0\) 的距离、(1303) 后的双端估计及等变性，
\(\operatorname{dist}(l,l_*)\le C\delta/\mu^2\)。
所以可以在所有这类相对积分中统一选用 \(g(l)=e^u\)，\(\|u\|\le C\delta/\mu^2\)。由近电步及两端 \(p,q\) 的上端，还可取唯一
\(a=\log(BA^{-1})\in\mathfrak h^E,\ \|a\|\le C\delta/\mu^2\)。
对两个横截取从 \(\mathscr P_B\) 到 \(\mathscr P_A\) 的正交同构
\[
        W_{AB}=P_A|_{\mathscr P_B}
           (P_B P_A P_B|_{\mathscr P_B})^{-1/2},\qquad
          \|W_{AB}q-q\|\le C\|a\|\|q\|/\mu .
                                                                    \tag{1316}
\]
由 (1309) 后的投影差上端和小邻域内正矩阵逆平方根的连续微分即得。

右乘每根 \(A_e^{-1}\) 后的电差是
\(e^{u_x}e^{q_e}e^{a_e} e^{-\operatorname{Ad}_{A_e}u_y}-e^{p_e}\)。
在实矩阵空间展开，得到
\[
       a+D_A u+(W_{AB}q-p)+\mathrm{Err},\qquad
 \|\mathrm{Err}\|\le C\Big((\|u\|+\|p\|+\|q\|+\|a\|)^2
                                      +\|a\|\|q\|/\mu\Big).
\]
一次项按表示微分等距嵌入，三个分量正交。粗界先使
\(\|\mathrm{Err}\|=O(\delta^2/\mu^4)=o(\delta)\)。
于是有
\[
   \|a\|+\|D_Au\|+\|W_{AB}q-p\|\le C\delta,\qquad
   \|u\|\le C\delta/\mu,\qquad \|\mathrm{Err}\|\le C\delta^2/\mu^2 .
\]
将 \(\|a\|^2\) 改回 \(H\) 的真实电弦平方只加 \(O(\delta^4)\)。故
\[
 \begin{split}
 \|g(l)\cdot Y_0-X_0\|_{\rm chord}^2
      =&\ \|A-B\|_{\rm chord}^2+\|D_Au\|^2+\|W_{AB}q-p\|^2\\
       &\quad +O(\delta^3/\mu^2).
 \end{split}                                                       \tag{1317}
\]
反过来，对 \(\|a\|+\|W_{AB}q-p\|\le c\delta\)，若
\(\|D_A u\|\le c\delta\) 且 \(c\) 足够小，相同展开及测地距与弦距可比保证属于近电步。这给后面的双向核对。

## 2　磁半权

逐面定义真实旋度微分
\[
 (C_A p)_f=\left.\frac{d}{dt}P_f(e^{tp}A)\right|_{t=0}P_f(A)^{-1}
                    \in\mathfrak m,\qquad
 \mathcal U_A(p)=\exp[-\|C_A p\|^2/(4h^2)] .
                                                                    \tag{1318}
\]
底表 \(A\) 可以非平坦。用 (1312) 中的块反号共轭在环境矩阵实内积中作正交的偶、奇分解。\(P_f(A)-I\) 是偶部，关于 \(p\) 的一次项在奇部。各面只用四边，有限交叠给全表的偶部误差至多 \(C\|p\|^2\)，奇部减一次项至多 \(C\|p\|^3\)。所以
\[
 \begin{split}
  R(A)&\le R(X_0)+C\|p\|^2\le C R(X_0),\\
  2S(X_0)&=2S(A)+\|C_Ap\|^2+O(R(A)\|p\|^2+\|p\|^4)
           =2S(A)+\|C_Ap\|^2+O(\delta^3/\mu^2).
 \end{split}                                                       \tag{1319}
\]
第一行和最后一行都用 \(R(X_0)\le C_0\delta=o(\mu^2)\) 及 (1307)。在任一面反向取积时，\(C_A\) 被左乘一个面上正交矩阵，二次型不变。

## 3　真正的体元消去

将 (1314) 右端乘 \(u_f,u_g\) 以外的部分，核取 \(B^<_{G,h}\)，记为 \(\mathfrak B(A,p;B,q)\)。对有贡献的每一对，均有
\[
 \boxed{\quad
 \mathfrak B(A,p;B,q)
       \le e^{\epsilon_h} B_{H,h}(A,B)
              \mathcal U_A(p)\, k_{h,r}(p-W_{AB}q)\,\mathcal U_B(q),
 \qquad
 \epsilon_h=C\left(\frac{\delta^3}{\mu^2h^2}
                    +V\left(h^2+\frac{\delta}{\mu^2}\right)\right)
       \le P(L)h^{241/250}.
 \quad}                                                            \tag{1320}
\]
这里 \(241/250=0.964\) 来自
\(3(99/100)-2-2(3/1000)\)。
若 \(\|a\|+\|p-W_{AB}q\|\le c\delta\)，还有相同右端将 \(e^{\epsilon_h}\) 改为 \(e^{-\epsilon_h}\) 的下端，可按需增大 \(C\)。这条下端只针对 (1314) 指定的截面选择，并不要求在支架的别处加正测度。

证明。由 (1317)–(1319)，电磁指数误差只给 (1320) 的第一项。商短图的概率密度为
\(j^V e^{O(\|u\|^2)}du\)，因为各站商度量指数图的中心一阶导消失。\(j=j_G/j_H\) 见 (1312)。余下关于 \(u\) 的高斯积分可对上端扩大到全空间，
\[
        \int_{\mathfrak m^V}e^{-\|D_Au\|^2/(2h^2)}du
                       =(2\pi h^2)^{VQ/2}/{\cal J}_0(A).
\]
下端由 (1317) 后的反向叙述保留 \(\|D_Au\|\le c\delta\)，这份积分占比至少
\(1-\exp(CV-c'\delta^2/h^2)\)。由 (1312) 和两底表的真实间距，
\[
  \sqrt{{\cal J}(A,p){\cal J}(B,q)}\,/{\cal J}_0(A)
    =\exp O\big(V(\delta^2/\mu^4+\delta/\mu)\big) .
\]
最后，按 [TRANSFER (1006)](../small-flat71/TRANSFER.md) 对两个群分别归一，
\[
 j^{E-V}j^V(2\pi h^2)^{VQ/2} z_{G,h}^{-E}
       =e^{O(Vh^2)}\,z_{H,h}^{-E}(2\pi h^2)^{-r/2}.
                                                                    \tag{1321}
\]
这用 \(\dim G-\dim H=Q,\ r=(E-V)Q\)。特别是每站商轨道、每边群纤维的体积都只出现一次。对标度 (1299)，上述所有余项由 \(\epsilon_h\) 吸收。

## 4　两张横截可以不同

令
\[
    F_b(A)=\tfrac12\operatorname{Tr}_{\mathscr P_A}
              \omega\big((P_A C_A^* C_A P_A)|_{\mathscr P_A}\big),
       \qquad \omega(s)=2\operatorname{arsinh}(\sqrt s/2).
                                                                    \tag{1322}
\]
可以等价地在 \(\mathfrak m^E\) 上取迹，因 \(\omega(0)=0\)。对每个 \(A,B\) 先把第二张横截以 (1316) 正交搬到第一张，原测试函数在各自纤维外置零。两端的 \(k_{h,r}\) 为同一正半定卷积的配对，故 [TRANSFER (1008),(1010)](../small-flat71/TRANSFER.md) 给
\[
   \|\mathcal U_A\, k_{h,r}(\cdot-W_{AB}\cdot)\,\mathcal U_B\|
             \le\exp[-(F_b(A)+F_b(B))/2] .
\]
单端核以 \(p/h\) 缩放，频率正是 (1322)，零空间也计入。二次型的相对谱基可以任意变化。

对原物理表的两端函数 \(f,g\)，分别用 (1313) 得 \(v_f,v_g\)。由于所有比较核非负，(1320) 只需在有贡献的双端对成立，最后对 \(H^E\) 可把近电步限制放掉。于是
\[
 \left|\left\langle f,\Pi B^<_{G,h}\Pi g\right\rangle\right|
    \le e^{\epsilon_h}
      \left\langle e^{-F_b/2}v_f,\,
                             B_{H,h}\, e^{-F_b/2}v_g\right\rangle .
                                                                    \tag{1323}
\]
右端只在非空纤维上取 \(F_b\)，两函数均为 \(H\) 的物理函数。原大电步的算子范数至多
\(\exp(CV-c\delta^2/h^2)\)，由弦距可比、留半电价和 \(z\) 比的行列和得出。这里没有倾斜。含权的定向版本先按 [SHIFT](SHIFT.md) 处理，再用 (1323)。
