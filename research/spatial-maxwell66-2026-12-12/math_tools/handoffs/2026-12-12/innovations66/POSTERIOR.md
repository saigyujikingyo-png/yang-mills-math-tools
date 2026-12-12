# 只给盒内原边记录，外部还能增加多少信息

## 1　局部后验的结论

令 \(Y\) 是原正边的连续 Gaussian 记录，精度 \(0<t\le C_0\beta\)，每根最多一次。要求至少覆盖 \(B_w\) 全部内边，内外记录分别写成 \(Y_{\rm in},Y_{\rm out}\)。其余记号同 [FIBER](FIBER.md)。令 \(\lambda=t/\beta\)，\(w^6\ell^{C_1}/\beta=o(1)\)，\(C_1\) 为充分大的固定常数。则
\[
 \boxed{\displaystyle
 I(O_w;\omega,Y_{\rm out}\mid Y_{\rm in})
       \le C\left[\frac{w^6\ell^{C_1}}{\beta}
                                  +\lambda w^3\right].}            \tag{52}
\]
此处外界 \(\omega\) 可给出整张真实原格中 \(I_D\) 之外的原边。\(Y_{\rm out}\) 可包括紧挨盒壁的每根原边。对于第 64 轮 (H13) 取 \(t=\sqrt\beta\,\ell\)，(52) 可用于 \(w=\lfloor\beta^{1/6-\delta}\rfloor\)，\(0<\delta<1/6\)。在 \(1/8<1/6-\delta\) 时，完整轨道与记录已能对独立对照作错误趋零的同源检验，而给盒内记录后外界仍渐近不增加该轨道的信息。

下文在界较小的区域给出显式局部后验。为给 (52) 证明，即使 \(\lambda w^3\) 不小，下面的二次估计也按原上端保留。对 \(t\le w^2\ell^{12}\)，整组信息由 (10) 直接以 \(Cw^6\ell^{C_1}/\beta\) 支付，以下设 \(t>w^2\ell^{12}\)。

## 2　从全格闭流方向扣掉自由盒梯度

记内盒边表至自由盒闭流的计数投影为 \(Q\)，用 [FIBER §2](FIBER.md) 的 \(F,H\)，各颜色取相同的标量基。置
\[
   \Gamma=Q G_0 F=F(F^*F)^{-1}
     \quad\text{在内盒},\qquad \Gamma=0\quad\text{在其余边}.
\]
第一个等号中先把 \(G_0F\) 限制到内盒。因为 \(F^*G_0F=I\)，投影公式给第二等号。于是
\[
        \|\Gamma\|\le Cw,\qquad
        \|H-\Gamma\|_{\rm HS}^2\le C(w^3+w^6/n^2).                  \tag{53}
\]
第一式用 \(G_0\) 在内盒的行和，外部误差已由 [CURVE §2](CURVE.md) 的 (37) 证明及截断环界给出。这里核内梯度损失也只按 \(w^3\) 计。

确实，对内盒单根原边 \(e\) 的一个坐标，令
\(\varphi=(\mathrm d_0^*\mathrm d_0)^+\mathrm d_0^*\delta_e\)
为自由盒顶点势。由自由边反射的一阶核，
\(|\varphi(x)|\le C U_3(x-e)\)。将 \(\varphi\) 在盒外延零，其全格梯度在内盒等于 \((I-Q)\delta_e\)，在过墙边只取壁上顶点值并带号。全格梯度与 \(G_0 F\) 正交，因为闭流无散度且全格差分与 \(G_0\) 交换。所以 \(e\) 行损失的二范数至多为上述过墙边表的 \(G_0\) 模，使用了 Bessel。

设 \(r=1+\operatorname{dist}(e,\partial B_w)\)。按距 \(e\) 的倍距壳 \(s\asymp 2^j r\) 分过墙边，每壳至多 \(Cs^3\) 项，各项至多 \(Cs^{-3}\)。在该壳的过墙边上，\(G_0\) 的绝对行和至多 \(Cs\)，因三维壁上的 \(U_2\) 求和有此界。故每壳的 \(G_0\) 模至多 \(C/s\)，整行至多 \(C/r\)。逐层平方求和至多 \(Cw^3\)，证 (53)。

## 3　已给框架时的联合参照律

仍先在成功位上给额外 \(C=(\omega,k,B_\perp)\)，由无记录的 (13)、(17) 得
\[
 E D(\mathcal L(z\mid C)\Vert\gamma_m)
             \le C w^6\ell^{C_1}/\beta,\qquad
 O_w=\Pi_w(z),\quad z=x+u,\quad
                    |u|^2\le C w^6\epsilon^2\ell^{16}.
\]
这里及以下在需要时增大固定 \(C_1\)。在 \(I_D\) 中转到给定 \(k\) 的框架。对内盒边将 \(Y/\sqrt t\) 减去
\(\sqrt t(I+\epsilon B_\perp)\)，其余活动边减去
\(\sqrt t\exp(\epsilon B_\perp)\)，给定的原边减去其精确均值。记结果为 \(Y'\)。与以下参照律的相对熵至多
\[
      \Delta=C\{w^6\ell^{C_1}/\beta+\lambda w^3\}. 
\]
参照律是先抽 \(C\) 的真实成功边缘，独立抽 \(z\sim\gamma_m\)，再令
\[
                    Y'=\sqrt\lambda\,\Gamma z+\xi .                \tag{54}
\]
补齐所有外部记录只增加可用信息，故可假设全部原边已报。

给出均值误差的细节。熵不等式用于固定行 \(h\) 的线性高斯函数，得到 \(E|\langle h,x\rangle|^2\le C\|h\|^2\)。外部标准化均值的平方和均值因矩阵指数 Lipschitz，至多 \(C\lambda\|H_{\rm out}\|_{\rm HS}^2\)。内部先用 \(\epsilon B\) 的线性展开，余项平方和至多 \(Ct\epsilon^4 w^4\ell^{12}\)。换 \(H x\) 为 \(\Gamma z\) 时另付
\[
       C\lambda\big(\|H-\Gamma\|_{\rm HS}^2+
                                      w^2\sup |u|^2\big).
\]
最后一项至多 \(C\lambda w^3\)，因 \(w^5\ell^{16}/\beta=o(1)\)。用 (53) 和 \(\lambda\le C_0\) 得总费用 \(\Delta\)。

给 \(C,Y\) 在 (54) 下的 \(z\) 后验为
\[
   N(b,\Sigma),\qquad
   \Sigma=(I+\lambda\Gamma^*\Gamma)^{-1},\qquad
   b=\sqrt\lambda\,\Sigma\Gamma^*
                   \Pi(k_x Y_e k_y^*/\sqrt t)_{e\in B_w}.            \tag{55}
\]
这里 \(\Pi\) 为逐边 Lie 投影。因为 \(F^* B_\perp=0\)，内盒上的 \(B_\perp\) 是自由顶点梯度，乘 \(\Gamma^*\) 恰为零。外部记录在参照律中没有得分。由 KL 链式法则，真实 \(z\) 后验至 (55) 的相对熵，在成功边缘上平均至多 \(\Delta\)。

## 4　从真实记录本身选框架

(55) 仍给了未知的 \(k\)。本节用 \(Y_{\rm in}\) 选一套 \(l_x\in G\)，使把 \(k\) 换成 \(l\) 后，读出轨道的后验仍有同量级上端。置 \(y=Y_{\rm in}/t\)。在内盒选取使下式成立的框架中最大边偏差 \(\max_e|l_xy_el_y^*-I|\) 最小的一套，
\[
           \mathrm d_0^*\Pi(l_xy_e l_y^*)=0 .
\]
可取任一 Borel 极小选择。可行集非空，因为最大化 \(\sum_e\langle l_xy_el_y^*,I\rangle\) 的群上极值点有该一阶方程。求取此选择只读原报告。

下面在给定原场的真实 \(k\) 框架中比较。记
\[
       k_xy_ek_y^*=I+E_e,\qquad
       E_e=e^{\epsilon B_e}-I+\xi'_e/\sqrt t,\qquad
       \delta_0=C(\epsilon\ell^3+\ell/\sqrt t).
\]
旋转后的 \(\xi'\) 仍逐边独立标准高斯。除 \(O(e^{-c\ell^2})\) 的条件噪声概率外，
\[
  \max_e|E_e|\le\delta_0,\qquad
  \left\|T^+\mathrm d_0^*\Pi\xi'\right\|_\infty\le C\ell,\qquad
  T^+=(\mathrm d_0^*\mathrm d_0)^+ .
\]
第二项来自自由顶点 Neumann 逆的一阶核行二范数一致有界，四维的 \(U_3^2\) 可和。这里使用的是未给报告以前的真实独立噪声。

首先存在一份可行框架使边偏差至多 \(C\ell\,\delta_0\)。方法同 [FIBER §4](FIBER.md)，把该处的对数换成
\(\Pi(e^{\phi_x}(I+E_e)e^{-\phi_y})\)。余项是一阶小量的乘积，因为在 \(E_e=0,\ \phi_x=\phi_y\) 时表示值为零。所得方程在 \(\max(w^{-1}\|\phi\|_\infty,\|\mathrm d_0\phi\|_\infty)\le C\ell\,\delta_0\) 球内收缩，系数 \(O(w\ell^2\delta_0)=o(1)\)，用 \(t>w^2\ell^{12}\)。因此实际选出的 \(l\) 也满足此边上端。

令 \(h_x=l_x k_x^*\)。共同左乘一份群元使某根点 \(h\) 为一，不改变最终的轨道后验。由边上端，相邻 \(h\) 距离至多 \(C\ell\delta_0\)，故在小球取 \(\phi_x=\log h_x\)，有
\(\|\phi\|_\infty\le Cw\ell\delta_0,\ \|\mathrm d_0\phi\|_\infty\le C\ell\delta_0\)。
在该相对框架展开，
\[
    \Pi(h_x(I+E_e)h_y^*)=\Pi E_e-(\mathrm d_0\phi)_e+N_e,\qquad
            |N_e|\le C(\|\phi\|_\infty+\ell\delta_0)\ell\delta_0.
\]
于是 \(\phi-\bar\phi=T^+\mathrm d_0^*(\Pi E+N)\)。根点值为零，故 \(\|\phi\|_\infty\le2\|\phi-\bar\phi\|_\infty\)。利用上面的高斯二范数估计和 \(T^+\mathrm d_0^*\) 的 \(Cw\) 行和，吸收 \(Cw\ell\delta_0\|\phi\|_\infty\) 后得到
\[
   \|\phi\|_\infty\le C\ell^{C}(\epsilon w+t^{-1/2}),\qquad
        \sqrt t\max_e|N_e|\le C\ell^{C}(\epsilon w+t^{-1/2}).       \tag{56}
\]
其中 \(w(\ell\delta_0)^2\) 可并入第一项估计，第二式用 \(t\le C_0\beta\)。这一步保留了噪声的实际平方和，若先对高斯逐项取模再沿 \(w\) 求和，会损失一个盒长。

## 5　丢弃框架与布局推论

令 \(\widehat b\) 用 (55) 中 \(l\) 代替 \(k\)，先在上文的根对齐下比较。因 \(\Gamma^*\mathrm d_0=0\)，(56) 得
\[
  \|\Sigma^{-1/2}(\widehat b-b)\|^2
       \le C\lambda w^6\ell^C (w^2/\beta+1/t)
       \le C\Delta .                                                \tag{57}
\]
第一式用了内盒有 \(O(w^4)\) 条边、\(\|\Gamma\|\le Cw\)。第二式用 \(w^5\ell^C/\beta=o(1)\)。噪声例外事件上用任意框架下由 \(\sum |Y_e/\sqrt t|^2\) 给出的多项式二矩上端与 Cauchy，所以 (57) 的平均形式也成立。

对任意概率 \(p\)，固定协方差时有
\[
 D(p\Vert N(\widehat b,\Sigma))
  \le2D(p\Vert N(b,\Sigma))+
                   \|\Sigma^{-1/2}(\widehat b-b)\|^2 .
\]
展开平方，再用 \( |\Sigma^{-1/2}(E_p z-b)|^2\le 2D(p\Vert N(b,\Sigma))\) 即可。以真实 \(z\mid C,Y,A_*=1\) 作 \(p\)，取平均。把两侧都推到精确轨道 \(\Pi_w(z)\)，共同根对齐无需实际给出，因为 \(\Sigma\) 与共同伴随作用交换且 \(\Pi_w\) 不变。所得比较后验
\[
        \mathcal R(Y_{\rm in})=(\Pi_w)_\# N(\widehat b,\Sigma)       \tag{58}
\]
只读盒内原报告。真实成功时后验到 (58) 的平均 KL 至多 \(C\Delta\)。故丢掉 \(C\) 的额外部分后，成功时的左端条件互信息至多 \(C\Delta\)。失败位按 [FIBER §5](FIBER.md) 处理，其条件互信息不超过该位下完整报告与外场的互信息。加二元位熵得 (52)。若求所有真实后验到 (58) 的平均总变差，可直接加失败概率和 \(C\sqrt\Delta\)。这里没有将失败位下的相对熵相对于 (58) 当作已控制。

**未知空弧次序。** 在 [WINDOW (I1)–(I4)](../innovations64/WINDOW.md) 中，令 \(Y\) 是一个 (H13) 窗的全部连续报告，可另给该页允许的端片 \(P\)。取任意确定的 \(N\) 个微盒，每个都在报告区内，位置只读相对布局坐标。各自的 \(Y_{{\rm in},j}\) 及 \(O_j\) 在两布局下有共同边缘。要求每个盒的 \(D_j\) 与其他微盒和预给端片分离。允许 \(N\) 随原格变化。则对公平 \(\pm1\) 布局号 \(\sigma\)，
\[
 \begin{split}
 I(\sigma;O_1,\ldots,O_N\mid P,Y)&\le C\sum_{j=1}^N\Delta_j,\\
 E|E[\sigma\mid P,Y,O_1,\ldots,O_N]-E[\sigma\mid P,Y]|^2
                                      &\le 2 C\sum_{j=1}^N\Delta_j .
                                                                    \tag{59}
 \end{split}
\]
按链式法则，第 \(j\) 项放大至
\(I(O_j;\sigma,P,Y_{{\rm out},j},O_{<j}\mid Y_{{\rm in},j})\)。
先取布局号，其贡献严格为零。固定布局后，\(P,O_{<j}\) 是该盒外场的函数，直接套 (52)。条件二元 Pinsker 给第二式。对于固定正物理厚度，允许跨许多层的布点；这里不允许把任意依赖观测值的位置当作提前确定的位置。

同法在 (H9) 的 [COARSE (45)](COARSE.md) 局部几何中，令 \(Y_{\rm near}\) 为目标粗盒周围任意增长到无穷的完整粗胞层数的记录。取内外两种报告在 (45) 的相同信息极限相减，有
\(I(O_B;\omega,Y_{\rm far}\mid Y_{\rm near})=o_R(1)\)。
由此得到 (59) 的固定有限个盒版本。若只取固定 \(K\) 层，则可用该页第 6 节的自由投影试验同 (45) 的信息差作为上极限。

**尚余的范围。** (59) 改善给定物理带报告后能额外从哪些原轨道中判别布局的估计。它没有给整组报告本身的布局号上端，也没有把 \(O(a^{-4})\) 个相接的微盒同时置入 (59)。这些条件互信息不能不加条件地逐盒求和。
