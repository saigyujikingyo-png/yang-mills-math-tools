# 真实酉电核至六阶

沿用 [第 72 轮 ZERO (C1)–(C7)](../small-coulomb72/ZERO.md) 的中心图和 [FREEZE (C8)](../small-coulomb72/FREEZE.md) 的坐标。三个空间周期 \(L_i\ge4\)，\(L=\max L_i,\ V=\prod_i L_i,\ m=3V\)。固定紧连通简单 Lie 群及忠实酉表示，\(d=\dim G\)。原 Wilson 密度、正边概率 Haar 和逐根电归一见 [SOURCES](SOURCES.md)。这里的电核不含磁半权，已将物理态乘真实根切片密度的平方根。选择零均值规变核代表只对同时共轭不变的输入作算子等同。

## 1　变量与展开

令 \(E=\ker D^*\)，其中 \((Db)_{rs}=b_r-b_s\) 为起点减终点。顶点零均值表空间记为 \(U\)，\(\Delta_U=(D|_U)^*D|_U\)。写 \(\widehat x\) 为三个常值边表，\(I_0 x=\widehat x/\sqrt V\)，\(E'=E\ominus I_0\mathfrak g^3\)。置
\[
 \begin{gathered}
 u=(\beta V)^{-1/6},\qquad \kappa=u^2,\qquad \tau=\beta^{-1/2}=\sqrt V\,u^3,\\
 y=u^2\widehat x+\tau z,\qquad
 y'=u^2\widehat{x'}+\tau z',\qquad x'=x+u\xi,\qquad
 z,z'\in E',\\
 d_z=z'-z,\quad \bar z=(z+z')/2,\quad
 v=I_0\xi+d_z,\quad X=\widehat x,\quad Y=\widehat\xi/2+\sqrt V\,\bar z,\\
      \bar y=(y+y')/2=u^2 X+u^3Y,\qquad y'-y=\tau v .
 \end{gathered}                                                      \tag{E1}
\]
记 \(G_s=g^{(su)}_0(x'-x)g^{(s)}_h(d_z)\)，两份 Gaussian 在各自正交空间按标准差归一。以下 \(K^\circ\) 表 (C4) 加大规变余核，并按 (C8) 乘 \(J_{\rm sc}\)，即相对于 \(dx'\,dz'\) 的酉核。\(g_y\) 为 (C1) 的商度量。对任意横向表 \(w\in E\) 定义
\[
 g_{t w}=I-t^2 M(w)-t^3 N(w)+O(t^4),\qquad
 {\cal H}(A,v)=\tfrac12(\langle v,A v\rangle-\operatorname{Tr}A).
\]
\(M(w_1,w_2)\) 是 \(M\) 的对称双线性极化，\(M(w,w)=M(w)\)。下文给出一个显式的背景无关多项式 \(C_0(v)\)。则
\[
 \boxed{\begin{split}
 K^\circ
 &=G_1[1+u^4 e_4+u^5e_5+u^6 e_6]+\mathrm{Err},\\
 e_4&={\cal H}(M(X),v),\\
 e_5&=2{\cal H}(M(X,Y),v),\\
 e_6&={\cal H}(M(Y)+N(X),v)+V C_0(v).
 \end{split}}                                                       \tag{E2}
\]
在双端 \(|x|+\|z\|,\,|x'|+\|z'\|\le u^{-1/100}\) 的窗口上，记 \(T_*=1+|x|+|\xi|+\|z\|+\|z'\|\)。固定 \(L_i\) 时有
\[
       |\mathrm{Err}|\le C(1+L)^C u^7 T_*^C G_{1+1/V}.             \tag{E3}
\]
所写多项式上端对 \(L=\beta^{o(1)}\) 也适用，证明见第 4 节。这里 (E3) 按带矩核使用，无须把 \(T_*\) 换成窗口上确界。与 [SERIES (3)–(6)](../spatial-shape72/SERIES.md) 的有限阶系数衔接时，只须对每个固定格比较系数。

## 2　商度量与图体积

令 \(T,H_e\) 取边起点、终点的顶点值，故 \(D=T-H_e\)。写
\[
 \begin{gathered}
 K_w b=([w_e,b_e])_e,\qquad A_{tw}=(T-e^{tK_w} H_e)|_U,\qquad
 R=\Delta_U^{-1},\\
 C_w=P_U(T+H_e)^* K_w|_E/2,\qquad
 C'_w=P_U D^* K_w^2|_E/6,\\
 G_1(w)=P_U(H_e^*K_w T-T^*K_w H_e)|_U,\qquad
 G_2(w)=-P_U(T^*K_w^2 H_e+H_e^* K_w^2 T)|_U/2 .
 \end{gathered}
\]
带参数的 \(G_j(w)\) 在本节表示顶点 Gram 系数，与 (E2) 的 Gaussian 积核按自变量区分。展开 \(A_{tw}^*A_{tw}\) 得 \(\Delta_U+t G_1(w)+t^2 G_2(w)+O(t^3)\)。由
\(J_{tw}=\int_0^1 e^{s t K_w}\,ds,\ e^{-tK_w}J_{tw}=J_{-tw}\)，
\[
       A_{tw}^*J_{tw}|_E=t C_w+t^2 C'_w+O(t^3).
\]
因此 (C1) 的正交消元给
\[
 \begin{split}
 M(w)&=(K_w|_E)^*K_w|_E/12+C_w^* R C_w,\\
 N(w)&=C_w^*R C'_w+(C'_w)^*R C_w-C_w^*R G_1(w)R C_w,\\
 J_2(w)&=[t^2]\log J_\perp(t w)\\
       &=\tfrac12\operatorname{Tr}(R G_2(w))
          -\tfrac14\operatorname{Tr}(R G_1(w)R G_1(w))
          -\tfrac12\operatorname{Tr} M(w).
 \end{split}                                                        \tag{E4}
\]
第一式的首项指把 \(K_w\) 限域到 \(E\) 后所取的 Gram。\(J_{tw}^*J_{tw}\) 是偶函数，所以 \(N\) 只来自规方向投影。对数体积使用 \(J_\perp=\sqrt{\det(A^*A)\det g}\)。\(J_\perp\) 的线性项为零，因为它是同时共轭不变的标量，且李代数无中心。由 (C1)，固定根体积 \(J_o\) 的对数也有同一二次项。

## 3　与背景无关的真实电项

下文 \([t^j]\) 取普通幂系数。对于 \(b\in U\)，令 \(B_b=\bigoplus_r\operatorname{ad} b_r\)。零均值规变体积 \(j_\perp\) 及单边归一给
\[
 \begin{split}
 j_2(b)&=[t^2]j_\perp(tb)
   =\tfrac16\operatorname{Tr}_U(P_U B_b^2|_U)
     -\tfrac18\operatorname{Tr}_U((P_U B_b|_U)^2),\\
 c_z&=\mathbf E_{a\sim N(0,I_{\mathfrak g})}
 \left[\tfrac1{24}\operatorname{Tr}_{\mathfrak g}\big((\operatorname{ad}a)^2\big)
      +\frac{\operatorname{ReTr}_{\rho} a^4}{24\dim_{\mathbb C}\rho}\right].
 \end{split}                                                        \tag{E5}
\]
第一式用 (C3) 和 \(J_{-tb}=I-t B_b/2+t^2 B_b^2/6+\cdots\)。第二式中 \(a\) 在最后一项表示其反 Hermite 矩阵。确实 \(s(e^{ta})=t^2|a|^2/2-t^4\operatorname{ReTr}_\rho(a^4)/(24\dim_{\mathbb C}\rho)+O(t^6|a|^6)\)，且单群 Haar 体积 \(\det J_{ta}=1+t^2\operatorname{Tr}_{\mathfrak g}((\operatorname{ad}a)^2)/24+O(t^4|a|^4)\)。由此
\(z_\beta=j_G(2\pi\tau^2)^{d/2}(1+c_z\tau^2+O_G(\tau^4))\)。
可在 \(|a|\le\tau^{-1/10}\) 用 Taylor 和固定 Gaussian 矩，余下由小球二次下端与球外正价格控制。

把原电价在零中点的四次项记为
\[
 P_4(v,b)=[t^4]\,\tfrac12\sum_{e=(r,s)}
             |e^{-t v_e/2}-e^{t b_r}e^{t v_e/2}e^{-t b_s}|^2 .
\]
它是有限个矩阵多项式。若单边括号展开为 \(t F_1+t^2 F_2+t^3F_3+\cdots\)，取
\(\langle F_1,F_3\rangle+|F_2|^2/2\) 即可。令
\[
 \boxed{\qquad
 C_0(v)=\tfrac14 J_2(v)-m c_z+
                   \mathbf E_{b\sim N(0,R)}
                        [\, j_2(b)-P_4(v,b)\,] .
 \qquad}                                                            \tag{E6}
\]
这里 \(R\) 是未乘 \(\tau^2\) 的协方差，\(j_2\) 使用零均值顶点图。原电归一、两端平方根和规变积分各只出现一次。

## 4　余项与真实核

由 (C4) 令规变变量 \(\phi=\tau b\)。先在 \(\|\phi\|\le\eta L^{-4}\) 的规变域，写
\[
 Q_{\bar y}=\tfrac12\|J_{\bar y} v+A_{\bar y}b\|^2,\qquad
 Q_0=\tfrac12(\|v\|^2+\langle b,\Delta_U b\rangle).
\]
将 \((y'-y,\phi)\) 同时乘以 \(t\) 后，电价在 \(t\mapsto-t\) 下不变。因此
\[
 \frac{\mathscr E}{\tau^2}=Q_{\bar y}+\tau^2 P_4(v,b)
   +O\!\left(\tau^2\|\bar y\|(\|v\|+\|b\|)^4
                      +\tau^4(\|v\|+\|b\|)^6\right).
\]
逐边 Taylor 至六阶即得，四次系数改取零中点用一次积分差。由于 \(\|b\|\le C L Q_0^{1/2}\)，
\[
   |Q_{\bar y}-Q_0|\le C L\|\bar y\| Q_0,\qquad
   |\mathscr E/\tau^2-Q_{\bar y}|\le C L^4\tau^2 Q_0^2 .
\]
在窗口中 \(L\|\bar y\|\le C L\sqrt V u^{2-1/100}=o(1/V)\)，且 \(\tau^2 Q_0\le C\eta^2 L^{-8}\) 最终成立。缩小固定 \(\eta\) 后两项合计不超过 \(Q_0/(16V)\)。

记 \(\operatorname{poly}(L)\) 表某一固定多项式上端。由 (C3) 及指数积分差，
\[
 \begin{split}
 j_\perp(\tau b)e^{-\mathscr E/\tau^2}
  &=e^{-Q_{\bar y}}+\tau^2 [j_2(b)-P_4(v,b)]e^{-Q_0}+\mathcal R_1,\\
 |\mathcal R_1|&\le
   \operatorname{poly}(L)(\tau^2\|\bar y\|+\tau^4)
                       e^{-(1-1/(8V))Q_0}.
 \end{split}                                                        \tag{E7}
\]
具体地，\(j_\perp\) 偶对称，四阶余项至多 \(\operatorname{poly}(L)\tau^4\|b\|^4\)，因为 \(P_U J_{-\phi}|_U\) 的逆有统一上端，对数行列式求固定次导数至多引入维数的固定次幂。指数的一次余项除上述误差外只付 \(\tau^4 P_4^2\) 型项，二次 Gaussian 的中点改零用 \(|Q_{\bar y}-Q_0|\)。这些固定次多项式统一用 \(Q_0^j e^{-Q_0/(16V)}\le C_j V^j\) 吸收。

对 \(b\) 的首项作 (C7) 的完整 Gaussian 积分，第二项取 (E6) 的零中点期望。补到全 \(U\) 的尾由 \(Q_0\ge c\beta/L^{10}\) 在 \(\|\tau b\|>\eta L^{-4}\) 时成立，故可预留 \(Q_0/(8V)\) 支付任意次 \(u\) 幂。原规变图外另有 \(e^{-c\beta/L^{10}}\) 的逐点尾，由 [ZERO §2](../small-coulomb72/ZERO.md)，对窗口内 \(\|y'-y\|=o(L^{-5})\) 可吸收在 (E3) 中。规变积分的体积按
\(\sqrt{\det\Delta_U}=J_\perp(0)\) 抵消。端点与电归一用
\[
 \begin{split}
   \frac{\sqrt{J_\perp(y)J_\perp(y')}}{J_\perp(\bar y)}
      &=1+\tfrac{\tau^2}4 J_2(v)
        +O\big(\operatorname{poly}(L)
           (\tau^2\|\bar y\|\|v\|^2+\tau^4\|v\|^4)\big),\\
  \left(\frac{j_G(2\pi\tau^2)^{d/2}}{z_\beta}\right)^m
      &=1-m c_z\tau^2+O_G(m^2\tau^4) .
 \end{split}
\]
第一式由对数体积作中点 Taylor，\([F_y,J_y^E]\) 的有界逆给出各固定阶导数的多项式上端，见 (C6) 的证明。用于 (E7) 次项时，\(J_\perp(\bar y)/J_\perp(0)=1+O(\operatorname{poly}(L)\|\bar y\|^2)\)。归一后 \(e^{-(1-1/(8V))Q_0}\) 积分至多给 \(C G_{1+1/V}\)，因为 \(r+s_0=3dV\)。由此
\[
 K^\circ=J_{\rm sc} h_{\tau,g_{\bar y}}(y'-y)+
        \tau^2 G_1 C_0(v)+O(\operatorname{poly}(L)u^8 T_*^C G_{1+1/V}).
\]
在所有已经带 \(\tau^2\) 的项里，商度量可换成 \(I\)，误差用 (C6)、(C11) 控制。最后对第一项用
\[
 I-g_{\bar y}=u^4M(X)+2u^5M(X,Y)
    +u^6(M(Y)+N(X))+O(\operatorname{poly}(L)u^7 T_*^C).
\]
一次微分产生 \({\cal H}\)，二次微分余项从 \(u^8\) 起，均由 (C11) 控制。即得 (E2)–(E3)。特别地，四次弦长、Haar 以及中点体积产生的 \(\tau^2\) 项在本阶完全不含慢坐标 \(x\)。

## 5　由 Markov 性给出反向核验

在没有磁权的根图内，原电核作用到常数为一，出图概率在 \(y=0\) 时指数小，由 [COLLAR (S19)–(S20)](../small-frame71/COLLAR.md)。故在 \(y=0,y'=\tau v\) 处按酉核积分，输入为
\(\sqrt{J_\perp(\tau v)/J_\perp(0)}=1+\frac12\tau^2 J_2(v)+O_L(\tau^3\|v\|^3)\)。
由 (E4)，\(M(v)v=0\)。于是 (E7) 的展开在 \(N(0,I_E)\) 下给确切恒等式
\[
       \mathbf E C_0(v)
          =\tfrac18\mathbf E\operatorname{Tr} M(v)
                                      -\tfrac12\mathbf E J_2(v).     \tag{E8}
\]
可以先取固定 \(L\)，在 \(\|v\|\le u^{-1/200}\) 作上述积分，外面由 (C5) 和小球尾去掉。加入磁快模后 \(v\) 的协方差会改变，不能把 (E8) 的数值直接移到能量计算。
