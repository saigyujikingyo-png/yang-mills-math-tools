# 真实三片中的一个局部高斯检验

## 1　保持哪个概率

记 \(R\) 为原方盒物理边长，\(a\) 为原格距，完整 Gauss 投影的一步正转移按真空本征值归一为 \(T\)，对应弧核 \(K_j=T^{j/a}\)。写 \(Z_R=\operatorname{Tr}K_R\)，
\[
 J=J_R(t)=\log\operatorname{Tr}K_t+
                \log\operatorname{Tr}K_{2R-t}-2\log Z_R.
\]
用同一空间、同一裸作用和同一投影。整格步按 Haar 积分，其他正实长度只作谱定义。设 \(1\le t\le R/2\)，取两个正格步 \(u<v\le R/2\)，满足 \(2u\ge t+2\)。在这段物理区间的每个 \(l=u,u+a,\ldots,v-a\)，置
\[
 c=R-l-a,\quad
 \omega_l(dx\,dy\,dy')=
 K_l(x,y)K_a(y,y')K_c(y',x)\,dx\,dy\,dy'/Z_R .
                                                                    \tag{1}
\]
\(x,y,y'\) 依次是普通圆上的三个完整空间片。\(p_l,p_{l+a}\) 是 \((x,y),(x,y')\) 的真实边缘，\(\omega_l^\top\) 对调 \(y,y'\)。下文也允许在 \(x\) 上保留一段真实路径 \(\gamma\)。路径总长 \(w\) 时，按时间顺序使用
\[
       M_w(dx_-,d\gamma,dx_+)\,
          K_l(x_+,y)K_a(y,y')K_c(y',x_-)/Z_R,\quad
                    c=R-w-l-a .                                    \tag{2}
\]
\(M_w\) 是宽 \(w\) 的真实带测度，空读数对两端的核为 \(K_w\)。为避免对 (2) 的三片费用作额外假设，第 2 节先证 (1)，第 5 节另行说明 (2) 的合法使用范围。

在固定盒和一组 \(J\le J_*<\infty\) 的细格上，[ARC (1)–(6)](../arc-pressure62/ARC.md) 有如下直接后果。存在条件于 \(x\) 的好集 \(G_l(x)\)，记
\[
 E_l=\{y,y'\in G_l(x)\},\quad \alpha_l=1_{E_l}\omega_l,\qquad
 \eta_l=1_{E_l}\sqrt{\omega_l\omega_l^\top}.
\]
两式中的根号按共同参照密度计算。则
\[
 \omega_l(E_l^c)=O_{R,J_*}(a^2),\qquad
 \sum_l\int \log\frac{d\alpha_l}{d\eta_l}\, d\alpha_l
                  \le \tfrac12 J+o_{R,J_*}(1).                      \tag{3}
\]
具体地，倾斜核 \(D_j=e^{m j}K_j/\sqrt{e^{mR}Z_R}\)，\(m=-(\log Z_R)'\) 表示固定转移下对时间的导数取负。置 \(F=D_l,\ G=D_c\)，按 [ARC (4)](../arc-pressure62/ARC.md) 的公共 \(L^2\) 包络 \(B\) 取好集 \(\min(F,G)>a^2B\)。可在片规范群上平均包络，使好集对 \(y\) 的独立规范变换不变。对 \(\phi=\operatorname{clip}(\log(F/G),\pm2|\log a|)\)，好集上
\[
 \log(d\alpha_l/d\eta_l)=[\phi(x,y)-\phi(x,y')]/2.
\]
将 \(E_l\) 补到全域只会增大积分，因为在交换对称的补集上，与 \(\omega_l-\omega_l^\top\) 的乘积非负。故每项至多
\(\int(p_l-p_{l+a})\phi/2\)。沿用 ARC 的线性项及两个相对熵即可。这里保留的是好集上的**对数费用**，仅从平方 Hellinger 距离的上端不能直接推 (3)。

## 2　把另一张片放进试验系数

固定 \(l,x\)。此时 \(\eta_l\) 在 \(y,y'\) 上为
\[
       h_{l,x}(y)\,K_a(y,y')\,h_{l,x}(y')\,dy\,dy',\qquad
 h_{l,x}(y)=1_{G_l(x)}(y)\sqrt{K_l(x,y)K_c(y,x)/Z_R}.              \tag{4}
\]
这里用对称核。\(h\) 非负且规范不变。

在空间片上选任意一批互不交的无向边集 \(\Lambda_i\)，每根边固定一个方向。用原酉表示的归一实 Hilbert–Schmidt 内积作环境欧氏坐标，电面系数记为 \(\beta>0\)，故时间规的单步电核正比于 \(\exp(\beta y\cdot y')\)。真实核还含两端磁面因子及时间键的 Gauss 平均。

任取有界实可测函数 \(g_i\)，可同时依赖 \(l,x\)，其余输入只为 \(\Lambda_i\) 上的环境变量。对这些变量要求在片的顶点规范变换下不变。不同 \(g_i\) 的参数和幅界可以不同。令
\[
 \begin{split}
 C_i g_i(y)&=E_\xi g_i(y_{\Lambda_i}+\xi/\sqrt\beta),\\
 m_{i,\pm}(y)&=E_\xi
    \exp\{\pm[g_i(y_{\Lambda_i}+\xi/\sqrt\beta)-C_i g_i(y)]\},\\
 \Psi_i(y,y')&=C_i g_i(y)-C_i g_i(y')
                   -\tfrac12\log m_{i,-}(y)-\tfrac12\log m_{i,+}(y').
 \end{split}                                                        \tag{5}
\]
\(\xi\) 为相应环境空间的标准实高斯。对 \(x\) 固定时，各块使用独立的辅助噪声。即使实际原场中各块强烈相关，仍有
\[
 \boxed{\qquad
      \sum_l\int\sum_i\Psi_i(y,y')\,d\alpha_l
                     \le \tfrac12 J+o_{R,J_*}(1).\qquad}             \tag{6}
\]
对给定的有限格，不同 \(l,x\) 上的选择不限于同一个公式。余项来自 (3)，与测试函数的个数和大小无关。

**证明。** 对 \(\sum_i g_i\) 使用[高斯半核 (5)](../strip-tilt59/PRODUCT.md)。为明确正半核的使用，先不积时间键，置
\(v_y(z)=\exp(\sqrt\beta\,y\cdot z-\beta|y|^2/2)\)，
参照为标准高斯。其两份乘积归一后，\(z/\sqrt\beta\) 分布为 \(y+y'+\xi/\sqrt\beta\)。设 \(g=\sum g_i,\ Cg=\sum C_i g_i,\ m_\pm=\prod_i m_{i,\pm}\)，两个半核为
\[
 a_y=v_y\frac{e^{(Cg(y)-g(z/\sqrt\beta-y))/2}}{\sqrt{m_-(y)}},
 \qquad
 b_y=v_y\frac{e^{-(Cg(y)-g(z/\sqrt\beta-y))/2}}{\sqrt{m_+(y)}}.
\]
同侧 \(a_ya_{y'}\) 的高斯积分用 Cauchy 上控到原电核，\(b_y b_{y'}\) 同理。交叉 \(a_y b_{y'}\) 则由 Jensen 下控到原电核乘以 \(e^{\sum_i\Psi_i}\)。\(Cg,m_\pm\) 规范不变。用两半时间键各自作 Haar 平均，再乘磁权及归一因子，以上三个比较仍适用于原核。两边各乘同一个 (4) 中的 \(h\)，在共同特征空间对两个向量作 Cauchy，得到
\[
          \int e^{\sum_i\Psi_i}\,d\eta_l
                         \le\int d\eta_l\le\int d\alpha_l .
\]
这一行也逐 \(x\) 成立，第二个不等式用 \(E_l\) 的交换对称性。若 \(\alpha_l\) 质量非零，以其归一概率对
\(e^{\sum_i\Psi_i}d\eta_l/d\alpha_l\) 用对数 Jensen，再乘回质量即得 (6)。零质量情形无贡献。上述高斯分割来自单个真实时间缝，远片 \(x\) 是 (4) 里的参数。没有向任一格步免费透露近片的其他历史。

## 3　两张被观测片的对称相对熵

令 \(\lambda_l\) 为 \(\alpha_l\) 的 \(x\) 边缘，保留原质量。给定 \(x\)，在归一的 \(\alpha_l\) 中记 \(\mu_i,\nu_i\) 为
\(y_{\Lambda_i}+\xi/\sqrt\beta,\ y'_{\Lambda_i}+\xi/\sqrt\beta\)
各自的概率律。两者均有逐点正的环境密度。记
\(A(\mu,\nu)=\int\sqrt{d\mu\,d\nu}\)。则
\[
 \boxed{\quad \sum_{l,i}\int\left[
  \tfrac14 D(\mu_i\Vert\nu_i)+\tfrac14 D(\nu_i\Vert\mu_i)
                    -\log A(\mu_i,\nu_i)\right] d\lambda_l(x)
                   \le \tfrac12 J+o_{R,J_*}(1).\quad}              \tag{7}
\]
确实，在 (5) 展开中心化因子，对条件期望中的对数用 Jensen 后，单项至少
\[
 \tfrac12\left[\mu_i(g_i)-\nu_i(g_i)-
                      \log\mu_i(e^{-g_i})-\log\nu_i(e^{g_i})\right].
\]
取 \(g_i=\tfrac12\log(d\mu_i/d\nu_i)\) 的对称截断得到 (7)。密度按 \(x\) 可测且在环境规范变换下不变。每个固定有限格，这两个高斯混合的均值支撑在同一个紧集内，对数比有常数加环境范数的线性上端，这也保证去截断有支配。式 (7) 是在空间块上求和，未假设给 \(x\) 后的不同真实片块独立。若直接从 (3) 对各块分别作数据处理，会多付块数。

## 4　只按真片平均噪声方差付费

令 \(g_i=g_i(l,x,\cdot)\) 的幅度至多一，记
\[
       V_i(y)=\operatorname{Var}_\xi
                        g_i(l,x,y_{\Lambda_i}+\xi/\sqrt\beta).
\]
对任意 \(|z|\le1\)，用 \(zg_i\) 代入 (6)。因 \(|g_i-C_i g_i|\le2\)，指数的二次余项给
\(\log m_{i,\pm}(z)\le e^2 z^2 V_i/2\)。
若块数至多 \(M\)，则
\[
 \begin{split}
 |z|\,\left|\sum_l E_{\omega_l}\sum_i
                        [C_i g_i(y)-C_i g_i(y')]\right|
 &\le \tfrac12 J+\tfrac{e^2z^2}4
                   \sum_l E_{\omega_l}\sum_i[V_i(y)+V_i(y')]\\
 &\hspace{1em}+o_{R,J_*,M}(1).
 \end{split}                                                        \tag{8}
\]
两种符号均可用。信号从好集补到真实概率，每步至多付 \(2M\omega_l(E_l^c)\)，总计 \(O_{R,J_*,M}(a)\)。方差项非负，可以直接补到整步。对 \(x\) 自适应的读数，(8) 中的期望仍按同一对 \((x,y)\) 或 \((x,y')\) 的实际边缘计算。对于
\(g_i(l,x,\cdot)=P_i(x)b_i(\cdot),\ |P_i|,|b_i|\le1\)，
可仅按原单片边缘上 \(b_i\) 的附加高斯方差给上端。这里不需要对所有原构型给最坏梯度上端。

## 5　远臂整条路径的限制

若 (2) 只把 \(\gamma\) 当作**给定同一张远片后独立生成的辅助标签**，可在 (1) 中固定 \(x\) 后先生成它，再在 (6)–(8) 积分。此时实际起点和终点仍为 (1) 的同一张远片。若 \(\gamma\) 是有正长度的真实带，给定端点后虽仍可形成两个相邻片的几何均值 (4)，但 (3) 的望远镜要重新支付两个端点之间的配分曲率。下文只使用 (1)，不将 (2) 的真实带当作免费标签。
