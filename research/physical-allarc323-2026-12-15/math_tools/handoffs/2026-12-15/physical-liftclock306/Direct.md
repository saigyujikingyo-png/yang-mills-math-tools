# HT6 的另一证明，固定均值处的面投影

[主文](Torus.md) §2.2 用 G25 的随高坐标移动的点规。本页用 H15 的两组列，在整个截面固定一个正交投影，另行得到 HT7–11 所需的同阶误差。两个证明各自使用一套截面阈值。

保留 \(s,r,D,L,b,e,d_0,\tau,v,J\)，只将 HT5 的 \(d,e_1\) 改为
\[
             d'=\beta^{-141/1000}/n,\qquad
             e_1'=\beta^{-89/200}.                                  \tag{HD1}
\]
仍满足 HT4。确实 \(b^3d_0/d'=O(\beta^{-1/200})\)，
\((d')^2/e_1'\lesssim\beta^{-11/3000}\)，\(e/e_1'=o(1)\)。因为 \(v(r)\le n r^3\)，本页需要的交叉费用满足
\[
 v(r) e_1'd'\sqrt J\lesssim
     \sqrt{1+\log\beta}\,\beta^{-89/200-141/1000}r^{7/2}/\sqrt n
     \lesssim \sqrt{1+\log\beta}\,\beta^{-91/6000}.              \tag{HD2}
\]

固定低坐标，和主文一样取未加源高坐标均值 \(a_*\)，\(A_0=B_0T\)，令 \(O\) 为 \(B_* W_* T\) 的像的一组正交列基。取
\[
   Y(z)=O^*F(U(a)),\qquad K_z=O^*B_{U(a)}W(a)T .
\]
因 \(K_*^*K_*\asymp A_0^*A_0\)、\(\|(K_z-K_*)K_*^{-1}\|\le C d'r=o(1)\)，\(Y\) 在凸截面单射。\(TK_z^{-1}\) 每行二范一致有界，故沿高坐标方向 \(v\)
\[
  |\partial_v^2\log |\det K_z||\le C\|Tv\|^2 .
\]
证明只需 G26 的第一组行。逐面有界局部矩阵 \(B_{U(a)}W(a)\) 的一阶导系数受面上 \(|(Tv)_j|\) 之和控制，二阶用平方和。将一次导数乘 \(TK_z^{-1}\) 取 Hilbert–Schmidt 范数平方，二次导数逐行与 \(O\) 的行配对取迹，均至多 \(C\|Tv\|^2\)。配合 G22、G23 和 \(\operatorname{Tr}(A_0^*A_0)^{-1}\le Cm\)，对均值处 Taylor 所付至多 \(Cm/\beta\)。

为比较均值处的体积，令 \(C_P=P^*\Delta_*P\)、\(\Pi=D_*P C_P^{-1}P^*D_*^*\)。由 G29 第一组上块的估计，
\[
 \log\frac{\operatorname{vol}(B_*(I-\Pi) W_* T)}{w(a_*)}
    \ge \ell(\Delta_*)-C(q\log\beta+m(e_1')^2J).                 \tag{HD3}
\]
这里 \(\operatorname{vol}L=\sqrt{\det(L^*L)}\)。具体地，给 \([(I-\Pi)W_*T, D_*P]\) 恢复第一组列的投影，再添低边列 \(W_* T'\)，方阵体积为 \(w(a_*)\)，添列范数至多一。上下堆叠 \([B_*;P^*D_*^*]\) 左乘原两组列。由于 \(B_*D_*=O(e_1')\)，该堆叠在两组列像上最小奇异值至少 \(\tau-C e_1'r\ge c\tau\)，仅有 \(O(q)\) 删维及秩差，因此所得体积至少 \(w(a_*)\exp(\ell(G_*)/2-Cq\log\beta)\)。另一面第一组下块为零，第二组体积至多 \(\det C_P\exp(C(e_1')^2\operatorname{Tr} C_P^{-2})\)。用交错及 G14 即 HD3。这段只用 \(\Pi\)，没有使用 G25 的 \(\mathcal L_*\)。

最后，
\[
 B_*(I-\Pi)W_*T K_*^{-1}=O-XY_1,\qquad
 X=B_*D_*P C_P^{-1},\quad Y_1=P^*D_*^* W_*T K_*^{-1}.
\]
有 \(\|X\|_{\rm HS}\le C e_1'\sqrt{mJ}\)、\(\|Y_1\|_{\rm HS}\le C d'\sqrt m\)，因 \(P^* D_0^*T=0\)、\(\operatorname{Tr} C_P^{-2}\le CmJ\)、\(\|K_*^{-1}\|_{\rm HS}\le C\sqrt m\)。另外 \(\|X\|\|Y_1\|\le C e_1' d' r^3=o(1)\)。沿 \(O-tXY_1\) 积分对数体积导数，伪逆范数至多二，故
\[
 \log\operatorname{vol}(O-XY_1)\le C\|X\|_{\rm HS}\|Y_1\|_{\rm HS}
                                     \le C m e_1'd'\sqrt J.
\]
于是把 HD3 左端换为 \(\log(|\det K_*|/w(a_*))\) 只须多付这个量。原 Jensen 换元给 HT6，右端误差改为
\[
          C\{q\log\beta+m[(e_1')^2J+e_1'd'\sqrt J+1/\beta]\}
                        \le C' m\log\beta/v(r).
\]
HD2 给最后一式。主文其余步骤不变。这一证明独立于 G24–28 的移动点规及 \(J^2/\beta\) 比较。
