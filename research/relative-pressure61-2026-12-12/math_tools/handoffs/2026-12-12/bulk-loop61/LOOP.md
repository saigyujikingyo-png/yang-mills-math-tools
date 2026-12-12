# 有向闭流的原场高斯积分与周长首项

采用 [LOG](LOG.md) 的原格、原律、\(\ell=\log(2+\beta)\)。固定 \(5<q<6\)，取
\[
        R=\lfloor\sqrt\beta\,\ell^{-q}\rfloor,\qquad
        a=C_*\ell^3/\sqrt\beta,\qquad
                     \varepsilon_\beta=\ell^{q+2}/\sqrt\beta .
\]
以下 \(G_0^\infty=(-\Delta)^{-1}\) 为 \(\mathbb Z^4\) 上标量 Green 算子，对一上链逐方向使用。假设在同一半宽 \(R/4\) 盒内给出若干确定实闭流
\[
         j_i=\sum_b c_{ib} j_{\gamma_{ib}},\qquad
          M_i=\sum_b |c_{ib}|m_{ib},\qquad
              D_i=\sum_b |c_{ib}|m_{ib}^2 ,
\]
\(\gamma_{ib}\) 为原闭合格路，长度 \(m_{ib}\ge1\)，\(j_\gamma\) 按有向经过次数在正边上累加。闭路可重复、自交、往返。各个 \(M_i,D_i\) 及所用指标数至多 \(\beta\) 的固定幂，所有路在该盒中不绕周期。令
\[
       v_{ij}=\langle j_i,G_0^\infty j_j\rangle,\qquad v_i=v_{ii}.
\]
\(v_{ij}\) 是真实首项中的共同协方差，不将平移后交叠或不交叠的格路当成独立。下面的 \(O(\beta^{-\infty})\) 表对任意给定固定 \(P>0\) 可取 \(O_P(\beta^{-P})\)。

## 1　方向和误差

在半宽例如 \(40R\) 的扩大盒中选 [LOG](LOG.md) 的 Coulomb 框架 \(W\)，锚在任一共同顶点 \(v_*\)。由该文扩大盒结论，在概率至少 \(1-\exp(-c\ell^2)\) 的事件上，整个扩大盒 \(\tau=1\)，且在中心半宽 \(4R\) 的盒内所有 \(|V_e-I|\le C\ell^2/\sqrt\beta\)。用 \(A_e=\Pi(V_e-I)\)。取各自固定颜色单位向量 \(T_i\)，记
\[
     X_i=\sqrt\beta\,\tau\sum_e j_i(e)\langle T_i,A_e\rangle,\qquad
             \Sigma_{ij}=v_{ij}\langle T_i,T_j\rangle .
\]
对每个 \(i\)，[INVERSE](INVERSE.md) 以 \(K_i^0=(G_0^\infty j_i)T_i\) 在整个扩大盒上的限制为输入，用同一中心的 \(\chi\)，得到 \(Y_i\)，记 \(Z_i=\tau Y_i,\ J_i=Z_iS-\beta^{-1}\operatorname{div}Z_i\)。按规定光滑延零。则对每个固定 \(m<\infty,\ m\ge1\)，
\[
 \begin{split}
      \|X_i-\sqrt\beta J_i\|_m
                  &\le C_m\varepsilon_\beta D_i+O(\beta^{-\infty}),\\
      \|\beta^{-1/2} Z_i X_j-\Sigma_{ij}\|_m
                  &\le C_m a M_i M_j+O(\beta^{-\infty}),\\
             \|Z_i\|_{\ell^2({\rm edges})}
                  &\le C\sum_b |c_{ib}|m_{ib}\sqrt{\log(2+m_{ib})}.
 \end{split}                                                       \tag{209}
\]
第三条是逐场上界。前两条除去 \(O(\beta^{-\infty})\) 后也在上述好事件上逐点成立。方向只动中心半宽 \(3R+2\) 内的原边。

**标量远场。** 每条长 \(m\) 的闭路在各方向的总系数为零。距该路起点 \(d\ge 4m\) 时，先减去 Green 核在起点的值，再按每个基点距起点至多 \(m\) 作差分。故其势的 \(k\) 阶格点差分至多 \(C_k m^2(1+d)^{-3-k}\)。在距整个支撑至少 \(cR\) 的截断环，该结论按 \(C_k m^2 R^{-3-k}\) 成立，即使 \(m\) 很大也可在半宽 \(R/4\) 的凸盒中连接基点。近区 \(d\le4m\) 用 \(m\) 项的 \(U_{2+k}\) 上界直接求和。由此
\[
 \|K_i^0\|_1\le C D_i R,\qquad
 \|d(\chi K_i^0)\|_1\le C D_i\mathcal L_R,\qquad
 \|K_i^0\|_2\le C\sum_b|c_{ib}|m_{ib}\sqrt{\log(2+m_{ib})}.         \tag{210}
\]
最后一式在近区用每项的二范数，在远区对 \(m^2 d^{-3}\) 平方求和，每条闭路远区的二范数为 \(O(m)\)。若 \(m>R\)，可直接用全盒的 \(O(m R^2),O(mR),O(m\sqrt{\mathcal L_R})\) 核和。每个闭路先单独计费，因此即使平移分散在更大区域，\(D_i\) 也只计**各自**长度的平方。

由 \(d_0^* A=0\)，
\[
          \langle d(\chi K_i^0),d A\rangle
          =\langle j_i T_i,A\rangle+\langle b_i,A\rangle,
                  \qquad \|b_i\|_1\le C D_i/R .
\]
这是 (177) 的同一内部标量 Laplace 等式。截断环上的 \(b_i\) 逐项至多 \(C D_i R^{-5}\)。在好事件上该配对的归一化误差至多 \(C D_i\ell^2/R\)。由 (202)、(203)、(210) 另付
\(C D_i[\sqrt\beta a^2\mathcal L_R+aR/\sqrt\beta]\)，均至多 \(C\varepsilon_\beta D_i\)。坏事件上所有量均为固定幂上界，故得 (209) 第一式。(198) 中反演在二范数也至多二，因一范数和一致范数的算子界，用 Schur 检验即可。于是有第三式。

**两方向的配对。** 在 \(\tau=1\) 及其导数为零处，记 \(\xi_x=(Y_i W_x)W_x^{-1}\)。由 (200)、\(U_3*U_2\le CR U_2\) 和 \(\sum_e U_3(e-u)U_2(e-v)\le C\)，
\[
       \|K_i-K_i^0\|_\infty\le C a M_i,\qquad
       \sup_x|\xi_x|\le C M_i .
\]
第二式由 (165) 与同一卷积界，锚点项亦如此。于是对支撑内边
\[
        Y_i A_e=(K_i^0)_e+\xi_x-\xi_y+O(a M_i).
\]
与 \(j_j(e)T_j\) 配对，顶点差分按闭流精确望远镜消去。得到第二式。更一般地若扩大盒中使用颜色相同但锚点不同的原闭路，须先共同搬运至此锚点后才可作这种线性配对。

## 2　高斯分部积分与条件矩

取盒外信息 \(\mathcal E\)，可将半宽取为 \(\lceil\sqrt\beta\rceil\)。设 \(B\) 是一个有界读数，沿 \(Z_i\) 的原分部积分成立，例如全场光滑，或在方向涉及的原坐标上光滑且乘截断后有可积的一阶导数。光滑实函数 \(f\) 读 \(X=(X_j)_j\)。令
\[
              r_i=X_i-\sqrt\beta J_i,\qquad
              b_{ij}=\beta^{-1/2} Z_i X_j-\Sigma_{ij}.
\]
则精确地有
\[
 \begin{split}
  E[B X_i f(X)\mid\mathcal E]
      &=\sum_j\Sigma_{ij} E[B\,\partial_j f(X)\mid\mathcal E]
              +\beta^{-1/2} E[(Z_iB) f(X)\mid\mathcal E]\\
      &\quad+E[B(r_i f(X)+\sum_j b_{ij}\partial_j f(X))\mid\mathcal E].
 \end{split}                                                       \tag{211}
\]
对 \(B=1\) 不需要任何额外假设。该等式是对 \(B f(X)\) 用原方向 \(Z_i\) 的一次条件分部积分，误差由 (209) 计。特别地
\[
         \|X_i\|_m\le C_m(\sqrt{v_i}+\varepsilon_\beta D_i
                                    +\sqrt a\,M_i)+O(\beta^{-\infty}).\tag{212}
\]
取更大偶数阶 \(m\)，在 (211) 用 \(B=1,f=X_i^{m-1}\) 后整体取期望。按 Hölder，
\(\|X_i\|_m^2\le \|r_i\|_m\|X_i\|_m+(m-1)(v_i+\|b_{ii}\|_{m/2})\)（零范数时直接成立），得到 (212)。

对固定有限表、归一化因子 \(s_i>0\) 及其逆至多 \(\beta\) 固定幂，若
\[
    v_i/s_i^2=O(1),\qquad
     \Delta_\beta=\max_i\big(\varepsilon_\beta D_i/s_i
                                  +\sqrt a\,M_i/s_i\big)=o(1),
\]
则 \((X_i/s_i)_i\) 对 \(\mathcal E\) 的所有固定阶条件混合矩在任意固定 \(L^m\) 中，距协方差 \((\Sigma_{ij}/(s_i s_j))\) 的中心高斯相应矩至多 \(C\Delta_\beta+O(\beta^{-\infty})\)。证明将 (211) 的 \(B=1\) 版本按 \(s_i\) 缩放，\(f\) 依次取单项式。由 (212) 控制各已归一化变量的所有固定阶矩，条件 Jensen 与 Hölder 给每次降阶误差 \(O(\Delta_\beta+\Delta_\beta^2)+O(\beta^{-\infty})\)。递推主项正是高斯的逐对收缩，允许协方差退化。此结论不声称整个大维度密度的总变差收敛。

## 3　原单环的周长范围

对单条原闭路 \(\gamma\) 锚在起点，长度 \(m_0\)，有
\[
   \big\|\sqrt\beta\Pi(U_\gamma-I)
        -\sqrt\beta\,\tau\sum_e j_\gamma(e) A_e\big\|_m
               \le C_m m_0^2\ell^4/\sqrt\beta+O(\beta^{-\infty}).  \tag{213}
\]
在好事件上按路径积望远镜，前缀和本边的乘积误差至多 \((C m_0\ell^2/\sqrt\beta)^2\)，反向边的 Lie 投影取负号。坏事件由多项式界吸收。对同一起点的若干闭路可直接联合使用，其他起点需共同框架。

若每根无向边至多使用一次，\(v_\gamma=\langle j_\gamma,G_0^\infty j_\gamma\rangle\ge m_0/16\)，因负 Laplace 的乘子至多 \(16\)。当 \(m_0\le\beta^{1/3-\delta}\)，\(\delta>0\) 固定时，取 \(s=\sqrt{v_\gamma}\) 有
\(\Delta_\beta\le C(\varepsilon_\beta m_0^{3/2}+\sqrt{a m_0})=o(1)\)。于是
\[
          \sqrt{\beta/v_\gamma}\ \Pi(U_\gamma-I)
\]
的所有固定阶条件矩趋于 \(g=\dim G\) 维标准高斯的相应矩，任意固定 \(L^m\) 中成立。对作用有
\[
        E[s(U_\gamma)\mid\mathcal E]
                =\frac{g v_\gamma}{2\beta}
                         +o_{L^m}(v_\gamma/\beta).                \tag{214}
\]
对此用 \(s(U)=|\Pi(U-I)|^2/2+O(|U-I|^4)\)；在好事件上 \(|U_\gamma-I|\le C m_0\ell^2/\sqrt\beta=o(1)\)，故四次项还可用投影坐标模的四次方控制。由 (212)–(213) 及 \(v_\gamma\le C m_0^2=o(\beta)\) 得 (214)。对固定条数轴段的简单闭路，\(v_\gamma\le C m_0\)，因为每条直段上的 \(U_2\) 对任一固定点求和一致有界。特别是矩形，(214) 上下均为周长除以 \(\beta\) 的量级。对一般曲折路径保留 \(v_\gamma\)，不将其擅自改为周长。
