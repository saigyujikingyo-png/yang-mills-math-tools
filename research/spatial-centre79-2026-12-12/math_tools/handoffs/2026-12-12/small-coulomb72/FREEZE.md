# 缩放窗口中的电核二次项

采用 [ZERO (C1)–(C7)](ZERO.md) 的中心图和核代表 \(k^\circ\)。下文 \(4\le L_i\le L\le\beta^{1/100}\)，对全部这类周期统一令 \(\beta\to\infty\)。窗口宽度 \(1\le\Theta\le\kappa^{-1/100}\)。不需长宽比下界。

## 1　缩放与结论

令 \(\widehat x\) 表每个顶点都相同的三条出边 \(x=(x_1,x_2,x_3)\in\mathfrak g^3\)，
\(I_0 x=V^{-1/2}\widehat x\) 为等距嵌入。写
\[
 \begin{gathered}
 E=I_0\mathfrak g^3\oplus E',\qquad E'=\{z\in E:\sum_v z_{v,i}=0
                                                        \text{ 对各 }i\},\\
 r_0=3d,\qquad r_h=2d(V-1),\qquad
 \kappa=(\beta V)^{-1/3},\qquad \tau=\sqrt V\,\kappa^{3/2},\\
 y=\kappa\widehat x+\tau z,\qquad
         dy=J_{\rm sc}\,dx\,dz,\qquad
 J_{\rm sc}=(\sqrt V\,\kappa)^{r_0}\tau^{r_h}.
 \end{gathered}                                                       \tag{C8}
\]
在两端都取 \(|x|+\|z\|\le\Theta\)。有 \(\|y\|\le2\sqrt V\,\kappa\Theta\)，且
\(L^5\sqrt V\,\kappa\Theta\le L^5\beta^{-33/100}V^{17/100}=o(1)\)。
所以 (C5) 适用，缩放后的酉核为 \(K_\kappa^\circ=J_{\rm sc}\,k^\circ(y,y')\)。

设 \(g_0^{(s)}\) 为 \(\mathfrak g^3\) 上标准差 \(s\) 的 Gaussian 密度，\(g_h^{(s)}\) 为 \(E'\) 上相同约定的密度。置
\[
 a=\tfrac12(x+x'),\qquad v_0=(x'-x)/\sqrt\kappa,\quad v_h=z'-z,\quad
 v=(v_0,v_h),\qquad
 G_s=g_0^{(s\sqrt\kappa)}(x'-x)g_h^{(s)}(v_h).
\]
于是 \(\delta/\tau=I_0 v_0+v_h\)，\(G_1=J_{\rm sc}h_{\tau,I}(\delta)\)。慢坐标的自由单步方差正是 \(\kappa\)。

以下矩阵均按 (C8) 的正交分解书写。常值背景 \(g_{\kappa\widehat a}\) 在格平移下不变，因 \(U\) 保持平移，故常值与非零动量严格分块。定义正半定二次矩阵
\[
  M(a)=-\tfrac12\frac{d^2}{dt^2}g_{t\widehat a}\Big|_{t=0}
              =M_0(a)\oplus M_h(a),\qquad
  {\cal H}_i(a,v_i)=\tfrac12(\langle v_i,M_i(a)v_i\rangle
                                   -\operatorname{Tr}M_i(a)),
       \quad i=0,h .                                                \tag{C9}
\]
显式矩阵见第 3 节。以下两种近似的误差分别受同一个上端控制，令 \(s_*=1+1/V\)，则
\[
 \boxed{\begin{split}
 |K_\kappa^\circ-J_{\rm sc}h_{\tau,g_{\kappa\widehat a}}(\delta)|
    &\le C L^{13}\kappa^{5/2}\Theta^2 G_{s_*},\\
 |K_\kappa^\circ-G_1[1+\kappa^2({\cal H}_0(a,v_0)+{\cal H}_h(a,v_h))]|
    &\le C L^{13}\kappa^{5/2}\Theta^2 G_{s_*}.
 \end{split}}                                                       \tag{C10}
\]
两行均可把 \(a\) 换成 \(x\) 或 \(x'\)，也可平均两个端点的近似。这里和下文的核为每一对 \((x,z),(x',z')\) 的密度，核比较不要求把快慢差限制在有界倍标准差内。特别地，
\[
       L^{13}\kappa^{5/2}\Theta^2/\kappa^2
          \le L^{13}\kappa^{12/25}\le \beta^{-3/100}\longrightarrow0 .
\]
固定 \(L_i\) 的对数窗口，以及 \(V\log L=o(\log\beta)\) 的空间盒均包含在上述范围。

## 2　冻结误差

对 \(g\) 满足 \(\|g-I\|\le 1/(8V)\)，置
\(F(g)=J_{\rm sc} h_{\tau,g}(\delta)\)。由行列式和指数求导，对 \(j=0,1,2\) 有
\[
       |d^j F(g)[N_1,\ldots,N_j]|
        \le C_j V^j\,G_{s_*}\prod_k\|N_k\| .                        \tag{C11}
\]
确实归一比至多 \(e^{C r/V}\)，一阶对数导数是
\((\operatorname{Tr}(g^{-1} N)-\langle v,Nv\rangle)/2\)，
二阶对数导数是 \(-\operatorname{Tr}(g^{-1}N_1g^{-1}N_2)/2\)。
用 \(g-s_*^{-2}I\succeq c I/V\) 支付 \(|v|^{2j}\)，得到 (C11)。若同时多一个 \(|v_0|\)，右侧可再乘 \(C\sqrt V\)。

令 \(u=(y+y')/2\)。因 \(\tau/\kappa=\sqrt{V\kappa}\le1\)，
\[
 \begin{split}
  &\|u\|_\infty,\|\kappa\widehat a\|_\infty\le C\kappa\Theta,\qquad
    \|u-\kappa\widehat a\|_\infty\le \tau\Theta ,\\
  &\|g_u-g_{\kappa\widehat a}\|\le C L^2\kappa\tau\Theta^2,\\
  &\|g_{\kappa\widehat a}-I+\kappa^2 M(a)\|\le C L^3\kappa^3\Theta^3,
       \qquad \|M(a)\|\le C L^2 |a|^2 .
 \end{split}                                                        \tag{C12}
\]
第二行用 (C6) 的 \(dg_0=0\) 与二阶导数界，第三行同理。所有中间矩阵均处于 (C11) 的球内。将 (C5) 乘 \(J_{\rm sc}\) 并用 (C11) 第一阶，对冻结误差得到系数
\(C(L^4 V^2\tau^2+V L^2\kappa\tau\Theta^2)\)。
从冻结矩阵继续在 \(I\) 处展开，线性增量为 \(-\kappa^2 M(a)\) 乘 \(dF(I)\)，正好给 (C9) 的两项。包括所有余项在内，系数至多
\[
 C\Big[
     L^4 V^3\kappa^3
   + L^2 V^{3/2}\kappa^{5/2}\Theta^2
   + V L^3\kappa^3\Theta^3
   + V^2 L^4\kappa^4\Theta^4
 \Big]\le C L^{13}\kappa^{5/2}\Theta^2 .
\]
核的宽度一直为 \(s_*\)。若改为一端 \(x\)，则常值表的逐边变化至多 \(\kappa^{3/2}|v_0|/2\)，(C12) 第二行只需多付 \(C L^2\kappa^{5/2}\Theta |v_0|\)。由 (C11) 后的带 \(|v_0|\) 界即可吸收，\(x'\) 同理。这证明 (C10)。

## 3　横向电度量的显式二次矩阵

令 \(T,H\) 分别取边起点和终点的顶点值，\(D=T-H\)。写 \(B_a\) 为边表的逐点算子 \((B_aw)_{v,i}=[a_i,w_{v,i}]\)，并令
\[
 C_a=\tfrac12 P_U(T+H)^* B_a|_E .
\]
则
\[
 \boxed{\qquad
 M(a)=\tfrac1{12}(B_a|_E)^* B_a|_E+C_a^*\Delta_U^{-1} C_a,\qquad
 M_0(a)=\tfrac1{12}\bigoplus_i(\operatorname{ad}a_i)^*
                                             (\operatorname{ad}a_i).
 \qquad}                                                            \tag{C13}
\]
确实 \(B_a\) 反对称，
\[
 J_{t\widehat a}=I+tB_a/2+t^2 B_a^2/6+O(t^3),\qquad
 A_{t\widehat a}=D_U-t B_a H|_U+O(t^2).
\]
所以 \(J^*J=I+t^2 B_a^2/12+O(t^3)\)。另一项由
\(A_{t\widehat a}^*J_{t\widehat a}^E=t C_a+O(t^2)\)
和 \((A_0^*A_0)^{-1}=\Delta_U^{-1}\) 得出。常值输入的 \(C_a\) 为零，因为去掉了顶点常值分量。如果直接保留根列又在冻结后假定格平移对称，上式的这一消去没有根据。

给非零动量 \(p\)，写
\[
 \ell_i=4\sin^2(p_i/2),\quad \ell=\sum_i\ell_i,\qquad
   E_p=\{w:\sum_i(1-e^{-{\rm i}p_i})w_i=0\}.
\]
在 \(E_p\) 上，
\[
 \begin{split}
 C_a(p)w &=\sum_i \tfrac12(1+e^{-{\rm i}p_i})[a_i,w_i],\\
 \langle w,M_h(a;p)w\rangle
      &=\tfrac1{12}\sum_i |[a_i,w_i]|^2+\ell^{-1}|C_a(p)w|^2 .
 \end{split}                                                        \tag{C14}
\]
这里复化取酉内积，全部动量求和还原实迹，共轭频率不再额外乘二。若定义 \(c_{\rm ad}>0\) 使
\(\langle\operatorname{ad}X,\operatorname{ad}Y\rangle_{\rm HS}
 =c_{\rm ad}\langle X,Y\rangle\)，则
\[
 \operatorname{Tr}_{E_p} M_h(a;p)
    =c_{\rm ad}\!\left[
       \sum_i |a_i|^2
        \left(\tfrac1{12}(1-\ell_i/\ell)+\frac{\cos^2(p_i/2)}{\ell}\right)
       -\frac{|\sum_i\sin(p_i)a_i|^2}{\ell^2}
       \right].                                                     \tag{C15}
\]
存在该常数因为对应自伴算子与伴随作用可交换，特征子空间均为理想。为得 (C15)，取 \(d_i(p)=1-e^{{\rm i}p_i}\)，则 \(P_{E_p}=I-d(p)d(p)^*/\ell\) 按颜色扩张。\(C_a(p)\) 延至所有边向量后与 \(d(p)\) 的乘积是 \(-{\rm i}\sum_i\sin p_i\operatorname{ad}a_i\)。代入 (C13) 便得。
