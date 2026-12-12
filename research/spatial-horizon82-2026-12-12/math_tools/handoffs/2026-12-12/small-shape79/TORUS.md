# 任意度量环面的平坦平移与完整快谱

取 \(b\) 维实内积空间 \(\mathfrak t\) 及任意满秩格 \(\Gamma\)，写 \(T=\mathfrak t/\Gamma\)。基底无需正交。对偶格约定为
\[
     \Gamma^*=\{\ell\in\mathfrak t:
            \langle\ell,\Gamma\rangle\subset 2\pi\mathbb Z\}.
\]
空间周期、\(L,V,E,h\) 用 [TUBE (1358)](TUBE.md)。本页以下假定 \(b>0\)，平凡环面的转移只有首值 1。取概率 Haar。记 \(p\) 为紧环面上一条电边或磁面的价格，取主角二次价格
\(p_2(x)=\operatorname{dist}_T(x,0)^2/2\)，或固定忠实 Wilson 价格。以下还允许任一连续偶价格，单位外严格正，单位附近有展开
\[
  p(q\bmod\Gamma)=\tfrac12|q|^2-P_4(q)+O(|q|^6),
      \qquad P_4\text{ 为四次齐次多项式}.
\]
内积已吸收二次系数，价格作用在每一整份色变量上。在 [STEP (1315)](../small-shape78/STEP.md) 的电归一中写为
\[
 \begin{split}
 z&=\int_T e^{-p(t)/h^2}\,dt,\qquad S(X)=\sum_f p(P_f(X)),\\
 B(X,Y)&=z^{-E}
   \exp\left[-h^{-2}\Big(\sum_e p(Y_e-X_e)
                                +\tfrac12 S(X)+\tfrac12 S(Y)\Big)\right].
 \end{split}                                                       \tag{1375}
\]
下文 \(O_*(a)\) 表绝对值至多 \(C(1+L+|\log h|)^C a\)，而 \(O(h^\infty)\) 表每个给定 \(n\) 下均为 \(O_n(h^n)\)。二者只在 \(L=h^{-o(1)}\) 的范围中使用。频率定义为
\[
   \lambda(p')=\sum_i\lambda_i(p'),\quad
   \lambda_i(p')=2-2\cos p'_i,\qquad
   \omega(t)=2\operatorname{arsinh}(\sqrt t/2),\quad
   D_0=\sum_{p'\ne0}\omega(\lambda(p')),\qquad \Lambda_T=e^{-b D_0},
\]
其中 \(p'\) 遍历周期动量。这里 \(\Lambda_T^{-1}\le e^{CV}\)。所有谱误差均以 \(\Lambda_T\) 作绝对单位。

## 1　平坦平移并非只含三个常边

取实余链差分 \(d_0,d=d_1,d_2\) 于站、边、面，取正向坐标次序。每个余链空间均取格点求和内积。令
\[
 K=\ker d\subset\mathfrak t^E,\qquad N=K^\perp,\qquad
 \Gamma_K=K\cap\Gamma^E,\qquad {\cal K}=K/\Gamma_K .
\]
平坦 \(T\) 边表群正是 \({\cal K}\)。事实上每个平坦表先在三条末缝分别减去其三份绕圈，余下表的每条积路只依端点。可在周期格的通用覆盖上用交换相邻坐标步和删反向步验证，再用零绕圈降回。于是余下是站函数的差分。提升这份站函数及三份末缝值到实空间即给平坦实提升。同一证明对格值边表给出 \(\Gamma_K\) 的生成元，即站差分与三条末缝，每项只要在 \(\Gamma\) 的固定基底上取值。由此 \(\Gamma_K\) 在 \(K\) 中满秩，任一非零对偶元 \(\xi\in\Gamma_K^*\) 有 \(|\xi|\ge c/L\)，因为有非零配对的某一生成元范数至多 \(CL\)。

对实或复 Fourier 表，非零动量上 \(d\) 是与向量 \((e^{\mathrm i p'_j}-1)_j\) 外乘。沿此向量的方向为零空间，在其正交补上 \(d^*d=\lambda(p')\)。故
\[
   K=\operatorname{im}d_0\oplus\{\text{按轴常边}\},\qquad
   \dim K=b(V+2),\quad \dim N=2b(V-1),\quad
   \|x\|\le CL\|dx\|\quad(x\in N).
                                                                    \tag{1376}
\]
(1375) 与同时加一份平坦边表的平移对易。取特征约定 \(f(X+u)=e^{\mathrm i\langle\xi,u\rangle}f(X)\)。Gauss 不变恰对应 \(\xi\perp\operatorname{im}d_0\)。将其余恒定的 \(\xi\) 与各方向的末缝配对，得到充要条件
\[
 \boxed{\quad
       \xi_{x,i}=\frac{L_i}{V}\ell_i,\qquad
           \ell_i\in\Gamma^*,\qquad
       |\xi|^2=\sum_i\frac{L_i^2}{V}|\ell_i|^2 .
 \quad}                                                            \tag{1377}
\]
特别是同一 \(i\) 的多个圆分量若不正交，费用中必须保留对偶格的全部交叉项。

## 2　一个覆盖全部小磁面的积坐标

置 \(R_*=(1+L+|\log h|)^4,\ r=h R_*\)。令
\({\cal U}=\{X:\sum_f\operatorname{dist}_T(P_f(X),0)^2\le r^2\}\)。
对其中的表令 \(F\) 为各面的最短实提升。因 \(d_2F\) 逐格落在 \(\Gamma\)，同时范数至多 \(Cr=o(1)\)，故为零。每个二维坐标面上的通量总和也落在 \(\Gamma\)，范数至多 \(Lr=o(1)\)，故为零。这消去 \(F\) 的常值 Fourier 项。非零动量用外乘与内乘的反对易式，任一闭面表均为恰当面表。取唯一 \(x\in N\) 使 \(F=dx\)，得到
\[
 {\cal U}\simeq {\cal K}\times\Omega,\qquad
     X=u+x,\qquad
     \Omega=\{x\in N:\|dx\|\le r\},\qquad \|x\|\le CLr .
                                                                    \tag{1378}
\]
反向的面实值均在小球，故以上表达没有重复。Haar 在图中是常数乘 \(du\,dx\)，其中 \(du\) 是概率 Haar，\(dx\) 是正交 Lebesgue 体积。这由相加映射在任一点的微分为 \(K\oplus N\) 直和给出。

若两端在 \({\cal U}\) 且 \(q\) 为 \(Y-X\) 的短实际提升，\(\|q\|\le r\)，则 \(F(Y)-F(X)=dq\)，因为差值模格为零且小。因此
\[
             y-x=P_Nq,\qquad u_Y-u_X=P_Kq\bmod\Gamma_K .
                                                                    \tag{1379}
\]
反过来从 \(X=u+x\) 和任一这样的短 \(q\) 出发，只要 \(y=x+P_Nq\in\Omega\)，就有 \(Y=X+q\in{\cal U}\) 及同一公式。

## 3　任一电特征的核

可先将 (1375) 限制到两端在 \({\cal U}\) 且步长 \(\|q\|\le r\)。此举对各特征块的算子范数误差统一为
\[
                  O\big(e^{-cR_*^2+CV}\big)=\Lambda_T O(h^\infty).
                                                                    \tag{1380}
\]
事实上 \(p\) 与主角平方全局可比，一端超界由该端磁乘子及电卷积收缩性控制。电步超界时提取一半指数，另一半电积分给 \(z_{\sqrt 2 h}^E/z_h^E\le e^{CV}\)，两方向 Schur 同界。截断保留全部平坦平移，故限制到特征不增误差。

取 \(j_T=\operatorname{covol}(\Gamma)^{-1}\)，定义
\[
 \begin{split}
 c_h&=\big[j_T(2\pi h^2)^{b/2}/z\big]^E,\quad
 M(x)=1_\Omega(x)\exp[-\tfrac1{2h^2}\textstyle\sum_f p((dx)_f)],\\
 a_h(q)&=\exp\big[h^{-2}(\tfrac12\|q\|^2-\textstyle\sum_e p(q_e))\big]
                 \quad(\|q\|\le r),\qquad
 a_h(q)=1\quad(\|q\|>r).
 \end{split}
\]
实自变量在 \(p\) 中总按格投影。单边高斯缩放和局部 Taylor 给 \(c_h=1+O(Vh^2)\)，主角二次时更是 \(1+O(Ve^{-c/h^2})\)。具体将 \(|q|>h^{3/4}\) 的尾按高斯压掉，球内四次余量除 \(h^2\) 后有界，取其高斯均值是 \(O(h^2)\)。由于
\(\sum_e |q_e|^4\le\|q\|^4\)，整个截断区有
\[
    \|a_h-1\|_\infty=O_*(h^2),\qquad
    M=(1+O_*(h^2))1_\Omega M_2,\quad
              M_2(x)=e^{-\|dx\|^2/(4h^2)} .
\]
写 \(k_{h,N}\) 和 \(\gamma_{h,K}\) 为协方差 \(h^2 I\) 的高斯密度和高斯测度。每个特征块在 (1378) 上去掉相位及常数半密度，扩零到 \(L^2(N,dx)\)。在 (1380) 的精度内，核为
\[
 {\cal B}_\xi(x,y)=c_h M(x) k_{h,N}(y-x) M(y)
          \int_K e^{\mathrm i\langle \xi,v\rangle}
                        a_h(y-x+v)\,d\gamma_{h,K}(v).
                                                                    \tag{1381}
\]
确实直接从原表按 \(q\) 积分，其测度为 \(j_T^E dq\)。分解 \(q=(y-x)+v\) 时正交行列式为一，由 (1379) 特征相位正是所写。图中常数半密度的比为一。放回 \(\|q\|>r\) 的高斯尾时再用两侧 Schur，得到 (1380)。这些式子不需要对 \({\cal K}\) 选取全局实对数。

## 4　完整比较谱

令 \(B_2=M_2 k_{h,N} M_2\) 表整个 \(N\) 上的振子。记 \(\lambda_s>0\) 为 \(d^*d|_N\) 的实本征值表，计重数。则
\[
     \operatorname{Spec}_{>0}B_2
      =\left\{\Lambda_T\exp\Big(-\sum_s n_s\omega(\lambda_s)\Big)
                     : n_s\in\mathbb Z_{\ge0}\right\} .
                                                                    \tag{1382}
\]
这是计重数的列表。证明逐坐标作 \(h\) 缩放，令 \(g_s=\sinh\omega(\lambda_s)\)。一维核的正首函数正比于 \(e^{-g_s z^2/2}\)，本征值为 \(e^{-\omega(\lambda_s)/2}\)，由平方配方或 [TRANSFER (1008)](../small-flat71/TRANSFER.md)。除首值并用正函数共轭后，在方差 \(1/(2g_s)\) 的高斯空间上成为自伴 Markov 核，给定 \(z\) 时下一点均值为 \(e^{-\omega}z\)，方差为 \(e^{-\omega}\)。对多项式是按次数三角的，最高次数 \(n\) 的系数恰乘 \(e^{-n\omega}\)，故正交多项式给全部本征值。多项式稠密可将正交补配高斯指数函数，其整函数的各阶 Taylor 系数为零，再用 Fourier 唯一性。按 (1376)，每个非零动量对应 \(2b\) 个实频率，复 Fourier 计数含成对的正负动量。首值乘积正是 \(\Lambda_T\)。

置 \(a_\xi=e^{-h^2|\xi|^2/2}\)。由 (1381) 内的标量 Fourier 积分，逐点有
\[
 |{\cal B}_\xi-a_\xi 1_\Omega B_2 1_\Omega|
           \le O_*(h^2)\,B_2 .
\]
右侧表示逐核界，故由正核支配得相同的相对范数界。去掉 \(B_2\) 的截断用端点磁尾即可。主角二次时这里的相对误差全为 \(O(h^\infty)\)。于是原转移在特征 \(\xi\) 的正谱按降序排列，缺项补零，与
\[
 \boxed{\quad
 a_\xi\Lambda_T\exp\Big(-\sum_s n_s\omega(\lambda_s)\Big)
 \quad}                                                            \tag{1383}
\]
按降序排列的列表逐项相差至多 \(\Lambda_T O_*(h^2)\)，主角二次时至多 \(\Lambda_T O(h^\infty)\)，一致于全部特征和序号。若有负谱则其绝对值也在相同误差内。理由是两次截断先在原特征空间比较，再在同构的近区间子空间上加零直和、用极小极大。两个大空间之间无需事先识别。Wilson 价格对应的核可直接由实矩阵环境高斯卷积的限制验证其正半定性。

这给每个特征块的全部谱，误差单位是快真空。要把首支和真空之间的差量读到 \(h^2|\xi|^2\) 及更高精度，需再保留 (1381) 中同一电核的抵消，见 [CHARGE](CHARGE.md)。
