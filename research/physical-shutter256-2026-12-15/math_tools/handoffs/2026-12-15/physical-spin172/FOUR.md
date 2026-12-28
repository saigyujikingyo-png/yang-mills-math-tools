# 四次矩版本，按四范数接受原规

2026-12-17，ES49–60。加强 [ES1–16](FRAME.md)。这页沿用同一批 DA 单盒输入。先给出可核验的高斯拼接端点，再改变盒内接受条件。下页 [ES61–70](POWER.md) 处理角和反向积分。三次矩版本可独立使用。

设 \(B=1+\log\beta\)，本页 \(\lesssim_B\) 允许乘 \(C B^j\)，\(j\) 固定。每只盒仍有两个提升和两份原场。单份定义
\[
 \mathcal T_\beta(U)=
            \min_h\sum_e(1+\beta|(h\cdot U)_e-1|^2)^2 .
\]
所需的输入为
\[
                         E_\rho\mathcal T_\beta\lesssim_B V .      \tag{ES49}
\]

## 1　四维高斯归一化的端点

按 [BT31–35](../physical-bath171/AREA.md) 的单盒读法，工作盒边长 \(\asymp\beta^3\)，每盒 \(M\) 点。这里、下文只对每只盒作它自己边缘律的期望。记 \(Y=L_1Y_c,\ G=L_1g\)。在成功部分，
\[
 \sup_e |Y_e|\lesssim_B1,\quad
 \sup_e E_c |G_e|^4\le C,\quad
 E\sum_e |Y_e-G_e|^2\lesssim_B M/\beta .
\]
末端高斯四次矩由 BT32 的点协方差给出。用
\[
                   |y|^4\le16|g|^4+4|y|^2|y-g|^2
\]
（按 \(|g|\ge |y|/2\) 分开）得 \(E\sum |Y_e|^4\le C M\)。故同一规下原边与条件中心边弦距的四次和，乘 \(\beta^2\) 后期望至多 \(C M\)。

用尺度 \(r_0=\lceil\sqrt\beta\rceil\) 的有界重叠帽。在工作盒内对**中心场**按 BT34 树规，帽内边离一的弦长记为 \(e^*_{\alpha,e}\)。由 \((e^*)^4\le 4(e^*)^2\) 及 BT32 的中心面平方界，
\[
       E\beta^2\sum_{\alpha,e}(e^*_{\alpha,e})^4
                  \lesssim_B \beta^2 r_0^2 M\beta^{-3}\lesssim_B M.
                                                                      \tag{ES50}
\]
按 [A5 后](../physical-return171/AREA-AUDIT.md) 的做法可把帽限制在工作盒内，跨工作盒的边单独按弦长二计。也可把跨工作盒的帽全部粗收，它们占比 \(O(r_0/\beta^3)\)。单盒失败质量按 BT31 比任意预定 \(\beta\) 负幂小，故 \(\beta^2\) 粗价可吸收。合并原边涨落时只用左右乘保弦长。

高斯拼接取 [RT52](../physical-return171/CUT.md) 的第二份恒等，\(Z_x\) 为标准四维高斯，\(W_e=Z_x-U_e Z_y\)，\(g_x=Z_x/|Z_x|\)。条件于所有帽规及原边，记 \(v=E_\xi |W_e|^2\)。联合高斯回归给
\(W_e=A Z_x+W_0\)，\(W_0\) 与 \(Z_x\) 独立，\(\|A\|_{\rm HS}^2+E_\xi|W_0|^2=v\)。有
\[
 \begin{aligned}
 E_\xi |g_x-U_e g_y|^4
  &\le C\beta^{-2}+C v^2
    \left(1+E_\xi\left[|Z_x|^{-4}{\bf1}_{|Z_x|\ge\beta^{-1/2}}\right]\right)\\
  &\le C\beta^{-2}+C B v^2 .                                       \tag{ES51}
 \end{aligned}
\]
第一项用球半径 \(\beta^{-1/2}\) 的概率和弦长二，其余用比值 \(2|W_e|/|Z_x|\)。径向密度正比 \(s^3 e^{-s^2/2}\)，截后负四次矩至多 \(CB\)。完整负四次矩发散。RT52 给 \(v^2\le C(r_0^{-4}+\sum_{\alpha\sim e}e_{\alpha,e}^4)\)，其中已用同一帽规作用于**原边**。将 ES50、51 相加并取轨道最小值得 ES49。未用到全格上的独立高斯近似。若直接把 BT36 的负三次矩换成完整负四次矩，这一步会失败。

## 2　四范数的非零散度坐标

在 ES6 后的局部坐标中，已有同壁代表 \(Z^0\)，取 \(b=\partial\Delta^{-1}u\)。有固定常数
\[
 \|Z^0\|_4+\|b\|_4\le c_2
 \quad\Longrightarrow\quad
     \exists\, Z,\quad\delta Z=u,\qquad
                  \|Z\|_4\le C(\|Z^0\|_4+\|b\|_4) .              \tag{ES52}
\]
这里先只读至少有一端为严格内点的边，固定壁边另加。沿 \((1-t)\delta Z^0+tu\) 延续，记当前目标为 \(u_t\)，\(b_t=\partial\Delta^{-1}u_t\)。由 [EF3](../physical-fibre171/CHART.md) 的两个四范估计
\[
     \|\partial\Delta^{-1}f\|_4\le C\|f\|_2,\qquad
     \|\Pi f\|_4\le C\|f\|_4,\qquad \Pi=\partial\Delta^{-1}\delta ,
\]
有 \(\|b_t\|_4\le C\|Z^0\|_4+\|b\|_4\)。当前小代表 \(Z\) 和起始 \(Z^0\) 间的相对内点规为 \(h\)。按 EF5
\[
              \partial h=h_x Z_e^0-Z_e h_y+R_e,\quad
          |R_e|\le C(|Z_e^0|+|Z_e|)|\partial h|_e .
\]
作用 \(\Pi\)，左边不变。首项及 \(b_t h_y\) 的四范投影分别由 \(C\|Z^0\|_4,C\|b_t\|_4\) 控制。对 \(D=Z-b_t\)，\(\delta D=0\)，故 \(\|\delta(D_e h_y)\|_2\le C\|D\|_4\|\partial h\|_4\)，因在每个内点减去右乘该点 \(h\) 的零散度。EF3 首式给
\[
 \|\partial h\|_4\le C(\|Z^0\|_4+\|b_t\|_4)
         +C(\|Z^0\|_4+\|Z\|_4+\|b_t\|_4)\|\partial h\|_4 .         \tag{ES53}
\]
取域足够小，在 \(\|Z\|_4\) 首次达到固定小常数前可吸收。又 \(|Z_e|\le |Z_e^0|+C|\partial h|_e\)，故首次达到不可能。ES6 保证开性，紧性和上述改进估计给闭性。ES6 后的单射无须改变。

对独立 \(u\sim N(0,\beta^{-1}I)\)，在每只提升盒有
\[
 \sup_e E\,\beta |(\partial\Delta^{-1}u)_e|^2\le C,\qquad
                  E\,\beta^2\|\partial\Delta^{-1}u\|_4^4\le Cr^4 .
                                                                      \tag{ES54}
\]
用盒的正规正弦基 \(\phi_k\)，\(1\le k_i<n_i\)，\(r\le n_i\le2r\)，特征值 \(\lambda_k=4\sum_i\sin^2(\pi k_i/(2n_i))\ge c |k|^2/r^2\)，有 \(|\partial\phi_k(e)|\le C r^{-3}|k|\)。所以点方差乘 \(\beta\) 至多 \(C r^{-2}\sum_{0<|k|\le4r}|k|^{-2}\le C\)。含接壁边也一样。四阶由高斯性给出。此处用的是辅助规坐标在 Dirichlet 盒中的实际协方差 \(\beta^{-1}\partial\Delta^{-2}\partial^*\)。

## 3　给壁规的四次延拓

ES3 的壁价改为 \(\sum_{E_W,j}(1+\beta v_e^2)^2\)，ES4 的幂改为 \(12\)，因壁上每点导数至多 \(C\beta^2\)。任取固定 \(A>0\)，取 \(K=B^{C_A}\) 为充分大的固定幂，以 \(1-O_A(B^{-A})\) 的概率，原试验全格四次价和两项壁价分别至多 \(CKV,CKV/r\)。对 ES49 的期望和网移平均用 Markov，再按 ES5 的树积分即得。\(K\) 可同时支付下文 ES54 的 Markov。

本页用
\[
 \begin{split}
 T_C&=\sum_{e\subset C}\beta^2(v_e^*)^4+
       r\sum_{e\in C\cap E_W}\beta^2\big((v_e^*)^4+v_e^4\big),\\
 A_C&=\beta^2\|\partial\Delta^{-1}u\|_4^4 .
 \end{split}                                                       \tag{ES55}
\]
则在同一概率上
\[
                        \sum_C(T_C+A_C)\le C K V .                \tag{ES56}
\]
若 \(T_C\le c\beta^2\) 取固定小 \(c\)，有同壁小代表
\[
                    \beta^2\|Z_C^0\|_4^4\le C T_C .               \tag{ES57}
\]
确实 ES11–12 的相对壁规满足
\[
 \operatorname{osc}_{\partial C} h
             \le Cr^{1/4}\|\partial h\|_{\ell^4(\partial C)} .
\]
在一个三维面上，从任一点沿最大格距的二进盒扩大到整面，裁去面外部分。相邻两盒的均值差至多 \(C s^{1/4}\|\partial h\|_4\)，因边长 \(\asymp s\) 的三维长方盒满足 \(\sum |h-\bar h|^4\le Cs^4\sum|\partial h|^4\)，沿各轴逐串 Jensen 即可。求几何和，再经相交面相接得壁振幅式。振幅由 \(C(T_C/\beta^2)^{1/4}\) 控制。ES12 的径向投影、向均值插值及单位化给
\[
 \sum_{e\subset C}|\partial h|^4
   \le C r\sum_{\partial C}|\partial h|^4+
                        Cr^{-3}\sum_{\partial C}|h-\bar h|^4
   \le C' r\sum_{\partial C}|\partial h|^4 .                       \tag{ES58}
\]
投影的重数仍是 \(O(r)\)，第二项用刚证的壁振幅。作用于试验场得 ES57。

## 4　接受和后向读数的修改

固定 \(0<\epsilon\ll c_0\)，使 \(4\epsilon\) 仍在 ES6 的小域。把 ES8 的截断换为 \(\zeta(\|Z_C\|_4^4/\epsilon^4)\)，其余包括行列式和高斯密度全不变。ES52、57 使 ES13 成为
\[
 l_C=0\Longrightarrow T_C+A_C\ge c\beta^2,\qquad
 l_C=1\Longrightarrow \beta^2\|Z_C\|_4^4\le C(T_C+A_C).            \tag{ES59}
\]
\(c\) 可依赖固定 \(\epsilon\)。第一分支仍使每条归属边都在 ES21 的小角图内。每组 ES20 的四个三维分量满足
\[
                \sum_{i=1}^4|(R_s z)_i|^4
                   \le\left(\sum_i |z_i|^2\right)^2
                   \le4\sum_i |z_i|^4 .                          \tag{ES60}
\]
故输出的四块非壁边联合四范不超过 \(\sqrt 2\,\epsilon\)。ES30 的指示改为联合四范至多 \(2\epsilon\)，其积分仍至多一。壁边只在输入的接受条件中出现，输出上不需壁小角条件。ES6 的行列式变化仍用逐边一范上端，实际求和见 [更宽的一道切带](POWER.md)。
