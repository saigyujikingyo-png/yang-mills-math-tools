# 矩形行列式与无穷体积系数

本页推广 [SHAPE](SHAPE.md) 的有限维计算。以下 \(\mathbf b=(r,\mathbf a)\in(0,\infty)^4\)，\(\mathbf a=(a_1,a_2,a_3)\) 为横向倍率，\(V_s=a_1a_2a_3,\ V_b=rV_s\)。一个格的各边格数为 \(n b_i\)，\(n=R d_m\)，仍沿原 \(R^4\) 的第 \(m\) 层。先只在边长为整数时写实际积分。用同一组路径和局部限制定义 \(W_{\mathbf b},Z_{\mathbf b}\)，完全按 SHAPE §1。若方向更换，先按带符号方向平均把路径改成共同起点的实际字再代入矩形。所有公式保持同一组系数，未把矩形的对称群当成立方格对称群。深字已截断，带宽以原 \(x_m\) 计。

定义
\[
 \begin{split}
  F_{\mathbf a}(r)&=2\sum_{j\in\mathbb Z^3\setminus\{0\}}
       -\log(1-e^{-2\pi r |j/\mathbf a|}),\\
  C_{\mathbf a}&=-\frac{V_s}{\pi^2}
               \sum_{\ell\in\mathbb Z^3\setminus\{0\}}|\mathbf a\ell|^{-4},\\
  f_{\mathbf a}(r)&=\tfrac D2\log V_s-\tfrac{3D}2\log r+D F_{\mathbf a}(r),\\
  G(\mathbf b)&= f_{\mathbf a}(r)-rD C_{\mathbf a}.
 \end{split}                                                        \tag{E1}
\]
乘除向量均逐分量。\(D=\dim G\)，函数 \(G(\mathbf b)\) 与群名按参数区别。令
\[
       B_n=n^4[3\log j_0+(3D/2)\log(2\pi\epsilon^2)+D\int f],
\]
其中 \(f\) 为 [TORUS](TORUS.md) 的四维符号。则
\[
 \boxed{\displaystyle
          \log Z_{\mathbf b}=V_b B_n+ L(X)+G(\mathbf b)+o(1).
       }                                                            \tag{E2}
\]
\(L(X)\) 是 [SHAPE (A2)](SHAPE.md) 的实际常数归一。对相同固定空间 \(\mathbf a\)，记
\[
                  B_{\mathbf a,n}=V_s B_n-D C_{\mathbf a}.
\]
若 \(u_n\to u>0,\ u_n n\) 为整数，\(r_h=\lceil(\log h)^2\rceil\)，则
\[
 \begin{split}
  \log Z_{(u_n,\mathbf a)}
         &=u_n B_{\mathbf a,n}+L(X)+ f_{\mathbf a}(u)+o(1),\\
  \log Z_{(r_h u_n,\mathbf a)}
         &\le r_h u_n B_{\mathbf a,n}+o(r_h).
 \end{split}                                                        \tag{E3}
\]
\(u_n\) 乘体积系数时必须保留精确值。

## 1　真空频率和

设 \(\omega(p)=2\operatorname{arsinh}(\sqrt{\Delta_s(p)}/2)\) 如 SHAPE §4。归一 Fourier 系数满足
\[
           \widehat\omega(l)=-\frac1{\pi^2|l|^4}
                                       +o(|l|^{-4}),\qquad |l|\to\infty .
\]
证明取小球内的光滑径向截断 \(\varphi\) 在原点为一且邻域内恒一。减去 \(\varphi(|p|)|p|\) 后，余项在零点附近为 \(O(|p|^3)\)，至四阶导依次损失一幂，由 \(\Delta_s=|p|^2+O(|p|^4)\) 的解析展开得到。四阶弱导可积，零点积分边界项消失。沿最大频率坐标用 Riemann–Lebesgue 即得余项 Fourier 系数为 \(o(|l|^{-4})\)。主项的球坐标积分是
\[
         \frac{1}{2\pi^2|l|}\int_0^\infty
                      \rho^2\varphi(\rho)\sin(\rho |l|)\,d\rho .
\]
分部积分三次，原点给 \(-2/|l|^3\)，其余任意快速衰减。故 Fourier 系数绝对可和，取空间格和得到
\[
   n\left[\sum_j\omega\left(2\pi j/(n\mathbf a)\right)
                                      -n^3V_s\int\omega\right]
      = n^4 V_s\sum_{\ell\ne0}\widehat\omega(n\mathbf a\ell)
          \longrightarrow C_{\mathbf a}.                         \tag{E4}
\]
一致于正紧形状，因 \(|\mathbf a\ell|\gtrsim|\ell|\)。

## 2　配分因子

[SHAPE §2–3](SHAPE.md) 的主图证明只需各边与 \(n\) 可比。因此 (A5) 在 \(V=V_b n^4\) 上仍成立。谐微分的乘积只用 \(V=\prod n_i\)，将 \(Y_i=n_i V^{-1/4}Y_i'\) 换元时仍是单位 Jacobian。固定形状上所有半径、逆阵界与 Fourier 截断可在形状紧集中统一。唯一需要重算的格和由 (E4) 给
\[
     \Sigma_{\mathbf b}^0(f)
        = V\int f-2\log(rn)-r C_{\mathbf a}+F_{\mathbf a}(r)+o(1).
\]
去零模乘积仍为 \((rn)^2\)，热和按空间波数指数尾一致收敛。将 \((D/2)\log V\) 与 \(-2D\log(rn)\) 合并即得 (E2) 及 (E3) 首行。长辅助格上，SHAPE §5 仅需空间最小频率下端 \(\gtrsim 1/n\)、保留模下端 \(\gtrsim 1/(r_h n)\) 和零扭角使真空和最小。其正指数混合论证对任何矩形也成立。因此长格上界中的真空和误差由 (E4) 给 \(r_h o(1)\)，余符号误差同样 \(o(r_h)\)，得 (E3) 末行。

\(G(\mathbf b)\) 对四轴对称、共同倍率零次齐次。齐次性直接代入 (E1)。对称性可只取 \(f=-\log\Delta\) 的纯标量格和，去掉体积项并加 \((1/2)\log V\)，极限即 \(G(\mathbf b)/D\)。左边逐格对称，故先得有理形状，再由连续性得一般情形。作为自检，在 \(\mathbf a=(1,1,1)\) 有
\(C_{\mathbf a}=F_{\mathbf a}'(1)-3/2\)，由对称性和齐次性使 \(G\) 在全等形状一阶导为零得到。

## 3　同一对带的局部核

在指定时间方向，以中心间隔 \(u n\) 的两带为端点，将全部段隙变量积分，定义非负核 \(U_u(y,z)\)。这里 \(u n\) 为整数，可按 \(n\) 变化，但 \(u\) 在正紧区间。纯带内因子各分给两端一半。截断半径 \(<l/4\)，带取 \(|t-c_i|\le l\)，\(l=\lceil(1+\log x_m)^8\rceil\)。由于只读起点相对坐标，核与整圈中其他间隔无关，且
\[
      U_v U_w=U_{v+w},\qquad
      \int U_v(y,y)\,dy=Z_{(v,\mathbf a)} .
\]
乘积为按带 Haar 的积分，恒等式来自在更长段隙内另冻一条中间带再积分。\(U_v\) 不必对称。记逐点几何平均
\[
 T_v(y,z)=e^{-v B_{\mathbf a,n}} \sqrt{U_v(y,z)U_v(z,y)} .
\]
这是实对称逐点非负核。由 (E3)、
\(\|T_v\|_2^2=e^{-2vB_{\mathbf a,n}} Z_{(2v,\mathbf a)}\)
与 [MOMENTS (M2)](MOMENTS.md) 的局部乘积恒等式，
\[
             \|T_v\|_{\rm op}\le1+o(1),\qquad
             \|T_v\|_2^2\asymp_v e^{L(X)}.                         \tag{E5}
\]
前式将 \(2r_h\) 次矩的 Hellinger 因子上估为一，再取 \(2r_h\) 次方根。长格 (E3) 在此用 \(2v\) 的倍数。连续核并非必需，固定格上有界可测且带空间是概率空间已足够。

还有一个只对固定个数的带使用的等式。对于 \(v,w>0\) 及其整格逼近，
\[
        \operatorname{Tr}(T_v T_w^2)
             =(1+o(1))e^{-(v+2w)B_{\mathbf a,n}} Z_{(v+2w,\mathbf a)}.
                                                                    \tag{E6}
\]
事实上，右边未计 \(1+o(1)\) 时乘以三条带联合密度与倒次序密度的 Hellinger 亲和度，正好为左边。三条间隔 \(v,w,w\) 的中心有一个交换第一条间隔两端而固定第三点的时间反射。故 [REVERSAL (A6)](REVERSAL.md) 原证明适用。具体地只要各中心分离 \(\gtrsim n\)，中心置换使所有时间差反号，就有 (A7) 和 (A8) 的主项消去。矩形空间的中心化频率仍满足 \(n|p_s|\asymp |k|\)，所有差分与求和上界保留。可令 \(v,w\) 依 \(n\) 趋于固定正数，但不把带间距趋零与 \(h\to\infty\) 同时进行。
