# 辅助横边的二阶差给无平台的纵向尾估计

2026-12-30。补入 [Chirp368 的 CH3–4 及 CH6](Chirp.md) 的同一商格和实支输入后，[首页 M1](Range.md) 的共同清单可以取成**单个纵整数**。本页不需要 \(\log(2+h_n)=O(R)\)，因此允许同一只立方体、同一层上 \(R\) 远早于校准时间。关键是先在辅助横边的三次迹中消掉 \(h_n\)，再沿斜时间只搬一组正项。

## 1　固定形状和有理斜格

用 \(R\) 表示增长的源长，\(Y\) 表示 G10 的固定大横边，\(z=r\)。固定 \(x=r/2\)，记
\[
 a_y(u)=uyzP_3(u,y,z),\qquad a=a_Y(x),\qquad
 Z_y^\theta(R,u)=\sum_i e^{u\mu_i(R,y,z)+2\pi i k_i\theta}.
\]
无上标表示零角。热时间 \(u>0\) 的共同四体积减法如原稿。下文常数可依赖固定形状和 \(m\)，与 \(R,n,h_n\) 无关。对所有大 \(R\) 及 \(K\ge C_0R^2\)，有
\[
 \boxed{\quad
 e^{-aR}\sum_{|k_i|\ge K} e^{x\mu_i(R,Y,z)}
             \ \le\ C(R^2/K+e^{-\kappa R}) .\quad}               \tag{M7}
\]
左边按长轴首项归一，分母中没有普通全迹。此式只在 G10 可选的辅助长方形上使用。

确实，令 \(q'=P_2(x,z)\ge1/(4m)\)，则
\[
 P_3(x,y,z)=q'+O(y^{-2}),\qquad
 P_2(y,z)\le q'/4+(x/y)^2q'.
\]
第一式用 P3 在一的差，误差常数不随 \(Y\) 变。将 G10 中的 \(Y\) 再取大，令
\[
 \mathcal Y=\{Y,Y/2,3Y/4,Y/4,3Y/8\},
 \qquad a_y(x)\le7a/8\quad(y\in\mathcal Y,\ y<Y),
 \qquad P_2(y,z)\le q'/3\quad(y\in\mathcal Y).
\]
\(a\) 仍有统一正下端及有限上端。每个 \(a_y\) 对 \(u\) 凸，因为在固定层先令长圆时间 \(l\to\infty\)，有 \(a_y(u)=\lim_l l^{-1}\log Z_y(l,u)\)，每个被取极限的函数按另一热轴对数凸。普通正紧段的上端及非负性给稍内段一致 Lipschitz 常数。

用 G15 的普通版本，正首指数在所用正紧小邻域远离零时，积分可去掉多项式前因子。确实二阶导上端 \(C e^{(l-1)a_y(u)}\) 的二次积分至多 \(C a_y(u)^{-2}e^{(l-1)a_y(u)}\)。所以 \(|Z_y(l,u)-h_n|\le C e^{l a_y(u)}\)。若首指数不知远离零，也可用 G15 的多项式版。对 \(b=1,3/2,2\)，
\[
       a_y(bx)\le a_y(x)(b/3+2/(3b))\le a_y(x) .
\]
这是 P3 和 \(P_2(y,z)\le P_3(x,y,z)/3\)。对固定 \(b\) 可把 \(x\) 换成 \(x+O(1/R)\)，右端再加 \(O(1/R)\)。故当 \(l=R+O(1),\, u=x+O(1/R)\) 时，由 [#120 L7](../physical-long120/README.md) 的三时二差得
\[
 |Z_y^\theta(l,u)-h_n| \le C e^{(a-2\kappa)R}
      \quad(y\in\mathcal Y,\ y<Y,\ \theta\in\mathbb T).
                                                                    \tag{M8}
\]
这里 \(\kappa>0\) 充分小，吸收了所有固定次多项式。另有
\[
 |Z_Y(l,u)-h_n|\le C e^{aR},\qquad
 |\partial_u Z_Y(l,u)|\le CR e^{aR},\qquad
 |\partial_l Z_Y(l,u)|\le C e^{aR}.                               \tag{M9}
\]
导数由 \(1/R,1\) 两种割线分别夹住，割线差把平台完全扣掉。

先取有理各边和 \(0\le h\le c/R\) 的有理实际位移。沿 CH6 令
\[
 q=\lceil R/x\rceil,\quad b=R/q,\quad s=b-h,\quad U_0=b-2h,\quad
 S=R-qh,\quad V=2S,\quad\phi=-U_0/V .
\]
取 \(u=t+\xi,v=\xi-t\) 这对斜坐标，\(D_y(U)\) 表示 \((U,\phi V),(0,V)\) 和两旁观边 \(y,z\) 的实际配分迹，减法体积为 \(UVyz/2\)。真换基给
\[
 \begin{aligned}
 D_y(b)&= Z_y^{h/R}(R,s),\\
 D_y(U_0)&= Z^{-qh/U_0}(S;\,U_0,y,z).
 \end{aligned}                                                     \tag{M10}
\]
第二式的热时间是 \(S\)，所移空间周期是 \(U_0\)。第一式从普通两列 \((s,h),(0,R)\) 得斜列 \((b,-U_0),(R,R)\)，以第二列减 \(q\) 倍第一列。第二式由普通 \((U_0,0),(-S,S)\) 把第二列加 \(q\) 倍第一列。两式分别保留各自原体积。用 [#106 (13)](../../2026-12-14/physical-additive106/README.md) 在短截面的一时二阶动量矩，第二式的真实亏量满足
\[
 0\le Z_y(S,U_0)-D_y(U_0)\le C(qh)^2 e^{S a_y(U_0)}.              \tag{M11}
\]
由 \(1-\cos v\le v^2/2\)，时间一以后逐项以首指数上控。与 [Audit §4](Audit.md) 相同，可把变化的短截面先用 #107 (5) 比到固定形状。该式不含 \(h_n\)。

## 2　在斜时间变化前先做横边二差

沿 \(y\) 切，在 \(U\) 变化中保持 \(V,\phi\) 不动。由 CH3–4 的总谱有
\[
 D_y(U)=\sum_j e^{y\lambda_j(U)},\qquad
 |\lambda_j'(U)|\le C(M-\lambda_j(U)),\qquad M=C_1 R .
\]
此处不调用 CH5 的全迹比值。核对 CH4 本身不需要 \(\log(2+h_n)=O(R)\)。斜时间复化去缝后，在 \(V/j_\pm\) 两外点由普通矩形上控。取 \(y=p\eta\) 作热时间，普通空间首指数 \(\le C R\) 单由压强单调及紧盒给出，故上端为 \(C_{n,R,\eta} e^{C R p\eta}\)。前因子可以含任意大的平台。取幂和收敛半径后只余 \(CR\)，再用 [G2–3](Transport.md) 的同一实支估计。特别地 \(C,M/R\) 与 \(\phi\) 分母及平台无关。所有有限 \(y\) 的迹都用同一谱，因切口无 \(y\) 时间插入。

对 \(w=Y,Y/2\) 记
\[
 B_w(U)=D_w(U)-2D_{3w/4}(U)+D_{w/2}(U)
       =\sum_j f_w(\lambda_j(U)),\qquad
 f_w(\lambda)=e^{w\lambda/2}(e^{w\lambda/4}-1)^2 .
\]
这些是逐根非负的真实二差，常数项相消。由 (M8)–(M11)，
\[
 \begin{aligned}
 0\le B_{Y/2}(U_0)&\le C e^{(a-2\kappa)R},\\
 0\le B_Y(U_0)&\le C e^{aR},\\
 |B_Y(U_0)-(Z_Y(S,U_0)-h_n)|
    &\le C e^{aR}((Rh)^2+e^{-2\kappa R}),\\
 |B_Y(b)-(Z_Y^{h/R}(R,s)-h_n)|
    &\le C e^{(a-2\kappa)R}.
 \end{aligned}                                                     \tag{M12}
\]
若直接对贴近零的 \(\lambda\) 比较 \(f_Y\) 的对数导数，会遇到奇点。先在 \(U_0\) 用恒等式
\[
 f_Y(\lambda)=e^{Y\lambda/4}(1+e^{Y\lambda/8})^2 f_{Y/2}(\lambda).
\]
于是 \(\lambda\le1\) 的总贡献至多 \(C_Y B_{Y/2}(U_0)\)。对 \(\lambda_j(U_0)>1\) 的有限根簇，实支不等式及 \(b-U_0=2h\) 给
\(\lambda_j(U)\ge\lambda_j(U_0)-C Rh\ge1/2\)，最后一步取小 \(c\)。在这段上
\[
 0<(\log f_Y)'(\lambda)
   =Y/2+\frac{Y/2}{1-e^{-Y\lambda/4}}\le C_Y .
\]
沿支搬到 \(b\)，只保留这些项，得到
\[
 B_Y(b)\ge B_Y(U_0)-C e^{aR}(Rh+e^{-2\kappa R}).                  \tag{M13}
\]
这里从未对不同形状的普通标记根逐个比较。

用 (M9) 比较 \((S,U_0)\) 和 \((R,s)\)，损失至多 \(C e^{aR}(qh+Rh)\)。代入 (M12)–(M13)，得
\[
 0\le Z_Y(R,s)-Z_Y^{h/R}(R,s)\le C e^{aR}(Rh+e^{-2\kappa R}).
\]
从 \(s\) 补到 \(x\)，每项亏量非负，且 \(0\le x-s\le C/R\)、\(\max\mu_i(R,Y,z)\le CR\)，故只付固定因子。最后用角连续性，并在 \(0\le\theta=h/R\le1/K\) 平均，\(|k|\ge K\) 时 \(1-\cos(2\pi k\theta)\) 的均值至少 \(1-1/(2\pi)\)。这就证明 (M7)。下文只需整数 \(R\)，未用任一增长截面上未经证明的动量矩。

## 3　同一个 \(k\) 适配连续长边，每只都能用指数窄窗

固定 \(0<\alpha\le1\)。在 [Audit §1–5](Audit.md) 的一致 G17 源端取 \(M=8\)、模 \(Q^2\)，先把 \(Y\) 定到满足本页 §1 和 G10，才指定 \(\epsilon<\min(\sigma,\kappa,\alpha,1)/20\)。由 M7 去掉 \(|k|>e^{\alpha R/2}\)，损失至多
\[
     C e^{aR}(R^2 e^{-\alpha R/2}+e^{-\kappa R})
                 =o(e^{(a-3\epsilon)R}).
\]
按 Audit §5 再删半时过深根，仍有至少 \(e^{10R}\) 份源根满足
\[
             c R^2\le |k|\le e^{\alpha R/2},\qquad
             (l,j)=(h,0),\qquad w\le CR .
\]
\(a\ge8(8+C_0+2)\) 留有充足余量。对有限多个预列余类分别按 \(k\) 分箱，有单个 \(k_0\) 至少 \(e^{8R}\) 份。用 G6 搬回 \((R,1,1)\)，再用[首页 M4](Range.md) 的整重数倍乘固定横向代表 \(H\)。倍数不依赖 \(R\)，故 \(k=pk_0\) 满足
\[
       k\equiv b_0\bmod Q,\quad cR^2\le |k|\le e^{\alpha R},
       \quad N_R((k,H,0),[0,CR])\ge e^{8R}.                      \tag{M14}
\]
每个 \(H_b\) 在选定 \(\alpha\) 后固定。也可取 \(H=0\)。本页源长可始终取整数，对实 \(R\) 可从 \(\lceil R\rceil\) 取源并将上面的 \(\alpha\) 先减半。

在 M1 的所有目标截面与方向，按 M5 后的路径送去 (M14)。每只目标的上窗内均有 \(e^{8R}\) 份，M6 逐只删下窗，至多每只 \(e^{R/2}\) 份。因 \(k\) 已相同，每只可**分别**分箱，不再需要同时取箱元组。上窗宽度至多 \(CR^2\)，故对所有目标可各选宽 \(e^{-R}\) 的真实闭子窗 \(I\)，有
\[
    \boxed{\quad N_t((k,Hv),I_{t,v})\ge e^{5R},\qquad
        N_1(U(k,Hv),I_{1,U,v})\ge e^{5R}. \quad}                  \tag{M15}
\]
各窗包含于 M1 的相应 \(J_t\)，包括连续区间 \(1\le t\le cR\)。每只只在相容实表中读根，未断言有一张有限格对齐全部实长度。换 \(R\) 得 M2–3 的同 \(k\) 版本。这里仅证明有一份高重数 \(k\)，没有上控原窗内其余标记。

若 \(R\ge\log(2+h_n)\)，还可对同一批目标加上 \(\mathbf p=0\) 的版本。在 (M14) 用 [G19](Consequences.md) 得 \(w\le C'R\) 内至少 \(e^{8R}/2\) 份精确三维全零根。再沿长轴缩到任意目标，得上窗。下窗改用 M6 证明中的全迹上端
\[
         \#\{w\le B\}\le e^{\eta B}(h_n+C e^{C t\eta^{-3}}).
\]
按 M1 的选时和足够小的 \(\delta\)，该数 \(\le e^{2R}\)，仍得 M15 的全零版。对更早的 \(R\) 只保证 (M14)–(M15) 的 \(k\ne0\) 版。全零结论仍在深负带，没有进入归首近零窗。
