# 横截体元和真实 Gauss 双线性型

沿 [LINE](LINE.md) 的全部约定。令 \(\mathscr X\) 为满足 (1301) 的一个可测、全规不变的内域，可施加任意进一步的全规不变限制。取每站标准后块为基点 \(l_*\)，定义
\[
 \begin{split}
 \mathscr P_A&=\ker D_A^*\subset\mathfrak m^E,\qquad
                    r=\dim\mathscr P_A=Q(E-V),\\
 \mathscr D&=\{(A,p): A\in H^E,\ p\in\mathscr P_A,\ X=e^p A\in\mathscr X,\
            \mathscr L(X)=l_*,\ (A,p)\text{ 为 (1304) 的短分解}\}.
 \end{split}                                                        \tag{1308}
\]
在这里不用 \(\mathscr X\) 的边界光滑。给每个 \(l\) 选一局部光滑代表 \(g(l)\in G^V\)。表示
\(X=g(l)\cdot(e^p A)\)
是单射坐标，因为 \(l=\mathscr L(X)\)，而在这一标架中 (1304) 的 \(A,p\) 唯一。反过来，(1307) 说明 \(X\) 都有这样的坐标。残余 \(H^V\) 的不同代表只改变 \(A\) 的规和 \(p\) 的始点标架。可由局部截面分片取可测代表。所有实际积分按各片分拆，不收取额外的覆盖次数。

## 1　微分

群切向使用右平凡化速度，用 \(a=\dot A A^{-1}\in\mathfrak h^E\) 表示。由 (1305) 求横截投影的微分，有
\[
   \|\dot P_A[a]\|_{\rm op}\le C\|a\|/\mu,\qquad
   \dot p=\zeta+\dot P_A[a]p,\quad
     \zeta\in\mathscr P_A,\quad
                   \dot P_A[a]p\in\operatorname{im}D_A .
                                                                    \tag{1309}
\]
确实 \(\dot D_A v= -[a_e,\operatorname{Ad}_{A_e} v_y]_e\)，
\(P_A\dot P_AP_A=0\)，由 \(D_A^*\dot P_A=-\dot D_A^*P_A\) 及 (1305) 控制从横截到纵向的块。另一块为伴随。这里含逆隙一次。为对照不同底表，还有
\(\|P_A-P_B\|_{\rm op}\le C\operatorname{dist}(A,B)/\mu\)，因为每个 \(p\in\mathscr P_B\) 满足 \(D_A^*p=(D_A-D_B)^*p\)，再交换 \(A,B\)。

在选定的点可取 \(g^{-1}\dot g=v\in\mathfrak m^V\) 为商水平提升，纤维局部正交基也可取在该点无切向连接系数。前者用 \(g\exp(v)\) 的局部截面，后者把该点的基投到邻近的横截再作极分解，(1309) 给出零切向一阶项。在这种基下，真实微分的右平凡化（再逐站规回标准标架）为
\[
 \begin{split}
 {\cal M}_{A,p}(v,a,\zeta)_e
    &=v_x-\operatorname{Ad}_{e^{p_e}A_e}v_y
           + B(p_e)(\zeta+\dot P_A[a]p)_e
           + \operatorname{Ad}_{e^{p_e}} a_e,\\
 B(p)&=\int_0^1\operatorname{Ad}_{e^{t p}}\,dt,\qquad
 {\cal M}_{A,0}(v,a,\zeta)=D_A v+a+\zeta .
 \end{split}                                                       \tag{1310}
\]
任一其他局部截面只给 \(v\) 所在列加上来自 \(H\) 规变的 \((a,\zeta)\) 列，并在底表、纤维作正交变换。另一纤维标架给 \(a\) 所在列加 \(\zeta\) 列。因此绝对行列式一致。底表切向、两种破缺方向在 \(p=0\) 正交，在 \(p\ne0\) 保留精确径向正交
\(\langle p,{\cal M}_{A,p}(v,a,0)\rangle=0\)，
由 \(B(p)^*p=p\)、(1307) 和 (1309)。此外，
\[
 \|{\cal M}_{A,p}(v,a,\zeta)-{\cal M}_{A,0}(v,a,\zeta)\|
   \le C\frac{\|p\|}{\mu}
         \left(\|D_Av\|^2+\|a\|^2+\|\zeta\|^2\right)^{1/2}.
                                                                    \tag{1311}
\]
各站度数固定，直接用 (1305)、(1309) 及
\(\|B(p)-I\|+\|\operatorname{Ad}_{e^p}-I\|\le C|p|\)
逐边求和。右侧相对系数是 \(O(\delta/\mu^2)=o(1)\)，保证上述坐标局部可逆。结合 (1307) 的单支选择，限制在可测子集后可逐片使用换元公式。

## 2　全部常数

记 \(j_G,j_H,j_{\cal L}\) 分别为 \(G,H,\mathcal L=G/H\) 上概率 Haar 或概率商测度相对 Riemann 体积的常数。商映射为黎曼浸没，所有纤维等距于 \(H\)。在商局部短截面和右 \(H\) 坐标中，竖直块对角为等距，水平块为商等距，因此 \(j_{\cal L}=j_G/j_H\)。定义
\[
      {\cal J}(A,p)=|\det{\cal M}_{A,p}|,\qquad
      {\cal J}_0(A)=\det(D_A^*D_A)^{1/2},\qquad j=j_G/j_H .
\]
\(dp\) 表 \(\mathscr P_A\) 的正交 Lebesgue 体积，\(dA\) 表 \(E\) 份概率 Haar，\(d\nu(l)\) 表 \(V\) 份概率商测度。那么
\[
 \boxed{\quad dX=j^{E-V}{\cal J}(A,p)\,d\nu(l)\,dA\,dp,\qquad
     \left|\log\frac{{\cal J}(A,p)}{{\cal J}_0(A)}\right|
            \le C V\|p\|^2/\mu^2 .\quad}
                                                                    \tag{1312}
\]
常数为 \(j_G^E/(j_H^E j^V)\)。行列式在零点由 (1310) 正交分裂。沿 \(tp,\ -1\le t\le1\)，对
\({\cal M}_{A,tp}{\cal M}_{A,0}^{-1}\)
求一阶、二阶导，算子范数分别至多
\(C\|p\|/\mu,\ C\|p\|^2/\mu\)，由 (1310) 直接得到。逆范数由 (1311) 一致有界。对数行列式的二次导数绝对值因而至多 \(C V\|p\|^2/\mu^2\)。一次导数在零点为零，因为共轭
\(\operatorname{diag}(I_n,-I_k)\)
（乘标量放到 \(G\)）固定 \(H\) 而在 \(\mathfrak m\) 全体反号，故 \({\cal J}(A,p)={\cal J}(A,-p)\)。这是体元本身的对称，不要求实际支架关于 \(p\) 反号不变。

后面还用到当 \(\operatorname{dist}(A,B)=o(\mu)\) 时
\[
     |\log{\cal J}_0(A)-\log{\cal J}_0(B)|
                    \le C V\operatorname{dist}(A,B)/\mu .
\]
这是 \(D_A,D_B\) 逐个奇异值的差不超过算子范数差，最小奇异值有 (1305) 下端。

## 3　Gauss 仅作一次相对积分

给定全规不变的 \(f\in L^2(\mathscr X,dX)\)，令
\[
 u_f(A,p)=j^{(E-V)/2}{\cal J}(A,p)^{1/2} f(e^p A),\qquad
 v_f(A)=\left(\int_{\mathscr D_A}|u_f(A,p)|^2\,dp\right)^{1/2}.
                                                                    \tag{1313}
\]
两函数的二范数等于 \(\|f\|_2\)。\(u_f\) 对同时的 \(H^V\) 规变不变，\(v_f\) 为真 \(H\) 物理表函数。空纤维置零。可先对有界可测的规不变代表证明再按二范数延拓。

若 \(\mathcal K\) 是对两端同时规变不变的核，记
\(X_0=e^p A,\ Y_0=e^q B\)。用 \(f_2\) 作第二个全规不变测试函数。对 \(\langle f,\Pi\mathcal K\Pi f_2\rangle\) 有精确表达
\[
 \begin{split}
 j^{E-V}\!\int &dA\,dp\,dB\,dq\
       \overline{u_f(A,p)}u_{f_2}(B,q)
       \sqrt{{\cal J}(A,p){\cal J}(B,q)}\\
       &{}\cdot\int_{\mathcal L^V}
                   \mathcal K(X_0,g(l)\cdot Y_0)\,d\nu(l) .
 \end{split}                                                       \tag{1314}
\]
外积分限于两份 \(\mathscr D\)。先用第一端的规将其还原成标准标架，在第二端重新用 (1312)，第一端的商测度便积成一。第二端变换截面时需同时改 \(B,q\) 的 \(H^V\) 坐标，不能把内积分单独当作对每个 \(B,q\) 都与截面无关。可在基点邻域专取 \(g(l)=e^u,\ u\in\mathfrak m^V\)。若给任意原表函数作输入，先取两边的 Gauss 平均即可，二范数不增。
