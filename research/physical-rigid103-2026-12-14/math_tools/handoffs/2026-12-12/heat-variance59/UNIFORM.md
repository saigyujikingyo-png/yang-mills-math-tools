# 从真实长条联合矩到逐输出点的后验协方差

本页将 [POSTERIOR](POSTERIOR.md) 的平均界升为**每个输出点一致的界**。使用同轮 [LINEAR (1)–(2)](../strip-tilt59/LINEAR.md) 和 [SHELL (108)–(123)](../bulk-soft59/SHELL.md) 的几何及分部积分。为避免把原律的局部矩直接当成最坏后验的局部矩，下面在一组任意给定的平移锚点上取平均。所有角度、时间键和热噪声仍按原 Wilson 作用与生成元 \(\Delta/2\) 归一。群取固定紧连通半单矩阵群和忠实表示。周期 \(L\) 为偶数，\(\beta\asymp\log L\)。

## 1　结论及量词

观测图 \(\mathcal G\) 为原格子图，有 \(L^\varepsilon\le N\le L^4\) 个顶点，\(\varepsilon>0\) 固定，最短圈假设同 ORBIT。\(Y_t\) 是所选边的独立群热观测。记
\[
     P_y(dq)=\frac{K_t(q,y)}{\nu_t(y)}\,\mu(dq),\qquad
     \lambda=e^{-2ct},\quad \epsilon=e^{-ct/2}.
\]
\(K_t\) 是给定原场 \(q\) 时的乘积热核，\(p_q\) 是先积顶点框架的轨道核，\(Z=\nabla_y\log p_q(y)\)。固定
\[
       0<\alpha<1/3,\qquad r=\lfloor\beta^\alpha\rfloor,\qquad
       K=(1+r)^4.
\]
下文的噪声时间满足 \(\epsilon=o(\beta^{-B})\) 对每个固定 \(B\) 成立。只使用有限个阶数，因此对每个固定 \(\alpha\) 也只需 \(\epsilon\le\beta^{-B_\alpha}\) 且 \(B_\alpha\) 充分大。特别地 \(N\lambda^2\le\beta^{B}\) 的任何固定幂窗口，均满足前一种假设。

定义
\[
       A(t)=C_{G,\alpha}K\lambda^2,\qquad
       B(t)=C_{G,\alpha}N\lambda^2
                   \big(\beta^{-2}r^{-2}+e^{-2\sigma t}\big).
\]
则对每个 \(y\) 存在同一个正半定矩阵 \(R_t(y)\)，独立于待预测的读数表，满足
\[
 \begin{split}
       \operatorname{Cov}_{P_y}(Z)&\preceq A(t)I+R_t(y),
              \qquad \operatorname{tr} R_t(y)\le B(t),\\
       -C_G\lambda I\ \preceq\ \operatorname{Hess}\log\nu_t(y)
                          &\preceq (C_G\lambda+A(t))I+R_t(y) .
 \end{split}                                                        \tag{14}
\]
给任意 \(k\) 列规范不变平方可积原表 \(\mathbf F\)，按 POSTERIOR 第 1 节定义条件协方差 \(C_t(y)\)、各列预测梯度 \(D_t(y)\) 及 \(W_t=D_t C_t^{\dagger/2}\)，逐点有
\[
       W_t W_t^*\preceq A(t)I+R_t,\qquad
       \operatorname{tr}(C_t^\dagger D_t^*D_t)\le k A(t)+B(t).       \tag{15}
\]
所有常数与表、体积、\(y\) 无关。\(B(t)\) 只支付一次。若取 \(\|\mathbf F\|_\infty\) 直接上控 \(C_t\)，会失去这一结构。第 5 节给出不要求有界的确定性二范数推论。

## 2　后验下的平移平均长条估计

令 \(\Gamma\) 为观测图的 \(N\) 个顶点，\(x\) 在 \(\Gamma\) 中均匀取值，独立于 \(q\sim P_y\)。固定任意格点偏移 \(z\)、方向和朝向，在 \(x+z\) 处放一个宽一长 \(k_0\) 的原矩形，记其平行移动为 \(U_{k_0,1}(x+z)\)。对于 \(1\le k_0\le C r,\ 1\le m<\infty\) 固定矩阶，统一于 \(z,y\) 有
\[
 \left(\frac1N\sum_{x\in\Gamma}
        E_{P_y}|I-U_{k_0,1}(x+z)|^m\right)^{1/m}
             \le C_{G,m,C}(k_0/\beta)^{1/2}.                        \tag{16}
\]
此处没有要求给定 \(y\) 后的 \(q\) 仍具平移不变性。

证明先在原律上联合估计。沿长方向取时间，把起步时刻在前后两个半圈的矩形分开，每批都能放入长至多 \(L/2+k_0<L\) 的一条开弧。在每批内将共享同一空间边和同一时间步增量的矩形错开颜色。不同锚点对应不同起始矩形，每个矩形只冲突至多 \(2k_0-2\) 个同列矩形，故两批共用 \(O(k_0)\) 种颜色。反向矩形先整体平移起点、改变取向，矩阵弦长在取逆及共轭下不变。

一色内沿共同的开弧固定时间规。令 \(X_i\) 为相应空间边两端的时间规值之差乘 \(\sqrt{\beta/k_0}\)，则 \(|X_i|=\sqrt{\beta/k_0}|I-U_{k_0,1}|\)。对任一子集 \(J\) 以及确定环境向量 \(u_i\)，由 LINEAR (2)
\[
       E_\mu e^{\sum_{i\in J}\langle u_i,X_i\rangle}
               \le \mathcal R_L e^{\sum_{i\in J}|u_i|^2/2}.
\]
每个 \(u_i\) 在同一条带的 \(k_0\) 个增量上重复，归一后正好支付 \(|u_i|^2/2\)。同色不共增量使平方和无交叉。此处是增量的确定系数联合上界，并未假定这些增量独立。由 LINEAR (1)，\(\log\mathcal R_L=o(\beta^{-B})\) 对每个固定 \(B\) 成立。

对每个 \(u_i\) 独立取协方差 \(I/2\) 的高斯再积分。若环境实维数为 \(d\)，得到
\[
           E_\mu e^{\sum_{i\in J}|X_i|^2/4}
                       \le \mathcal R_L\,2^{d|J|/2}.
\]
故一色 \(\mathcal C\) 中尾数 \(H_u=\sum_{i\in\mathcal C}1_{\{|X_i|>u\}}\) 满足
\[
            \log E_\mu e^{H_u}
                 \le\log\mathcal R_L+C_G|\mathcal C|e^{-u^2/4}.
\]
这是将 \(e^{H_u}=\prod_{i\in\mathcal C}[1+(e-1)1_{\{|X_i|>u\}}]\) 展开，对每个子集同时使用上界。

每个观测边的 \(\log k_t\) 及其固定一、二阶导数都是 \(O_G(\epsilon)\)。边数至多 \(4N\)，故相对熵
\[
          D_{\rm KL}(P_y\|\mu)\le C_G N\epsilon
\]
对所有 \(y\) 成立。用 \(E_{P_y}H_u\le D_{\rm KL}(P_y\|\mu)+\log E_\mu e^{H_u}\) 并合并颜色，得
\[
    \frac1N\sum_i P_y\{|X_i|>u\}\le C_G e^{-u^2/4}
                   +C_G k_0(\epsilon+N^{-1}\log\mathcal R_L).      \tag{17}
\]
上式只需 Jensen 作用于 \(e^{H_u}d\mu/dP_y\)。把尾积分截到直径 \(2\sqrt{\beta/k_0}\)，第二项对每个固定矩阶都可忽略，得到 (16)。所有观测点和所有确定偏移使用同一个上端，无须为偏移数做并集。

## 3　带外力的轴规曲率估计

取任一固定取向，令 \(p=p(x)\) 是以 \(x\in\Gamma\) 为基点的面，\(\mathcal E_{p}\) 为半宽 \(2r+4\) 的盒外信息。对任意固定 \(m<\infty\) 和固定的有限个表示，有
\[
 \left(\frac1N\sum_{x\in\Gamma}
     E_{P_y}\left|E_{P_y}[\chi_\pi(U_{p(x)})\mid\mathcal E_{p(x)}]
                    -\left(\dim\pi-\frac{c_\pi\dim\pi}{4\beta}\right)
                          \right|^m\right)^{1/m}
            \le C_{G,\pi,m,\alpha}\,\beta^{-1}r^{-1}.                \tag{18}
\]
以下逐段说明从 SHELL 的原证明到 (18) 所需的修改。所有无下标矩范数均在 \(\Gamma\) 的均匀律乘 \(P_y\) 上取。\(y\) 从头到尾固定。

首先保留该文 (108) 的截断离散势 \(h_p\)、同一深度 \(H=20(J+3)r\) 的角点轴规以及同一整数 \(J\)，要求 \((J+1)(1-3\alpha)\ge\alpha\)。设
\[
           w_r=\sqrt{r/\beta},\quad \theta=r w_r,\qquad
           S_y=S-\beta^{-1}\sum_{e\in\mathcal G}\log k_t(q_e,y_e)
                      =S+\mathcal V .
\]
单边 \(\mathcal V\) 的一、二阶导至多 \(C_G\epsilon/\beta\)，不同边之间二阶导为零。这里 \(S\) 为原 Wilson 总作用，\(P_y\) 的密度正比于 \(e^{-\beta S_y}\)。轴规只用于定义矩阵和向量场，计算分部积分时保留原边坐标。没有把外力误认为规范不变势。

轴规中任意相对位置的非树边可分解成至多三条确定偏移的宽一矩形，长度至多 \(2H\)。由 (16) 得该边 \(V_e\) 和任一相对位置的面 \(P_f\) 的
\[
   \|V_e-I\|_m\le C_m w_r,\quad
   \|P_f-I\|_m\le C_m\beta^{-1/2},\qquad
   \|F_f-(dA)_f\|_m\le C_m w_r^2 ,
\]
其中 \(F_f=\Pi(P_f-I), A_e=\Pi(V_e-I)\)。这些即 SHELL (109) 在新矩范数下的版本。其 (110) 的方向微分估计仍成立。对 \(Y=Y_{p,T}\)，由其自身系数导数为零及 (108)
\[
            |Y\mathcal V|\le C_G\epsilon r/\beta,\qquad
            |Y^2\mathcal V|\le C_G\epsilon/\beta .
\]
沿 \(Y\) 的系数散度为零且所有动边仍在条件盒内。对每个固定 \(x\)，固定外部再分部积分，故有严格等式
\[
       \beta E_{P_y}[F_{p,T}^2\mid\mathcal E_p]
        =E_{P_y}[2Y F_{p,T}-Y^2 S_y\mid\mathcal E_p]
               +\beta E_{P_y}[(F_{p,T}-Y S_y)^2\mid\mathcal E_p].   \tag{19}
\]
正方项内的外力按 \(\sqrt\beta|Y\mathcal V|\) 支付，趋零快于任意固定逆幂。

对 \(F_{p,T}-Y S\) 使用 SHELL (113)–(116) 的原代数展开。它仍使用未扰动的 \(S\)，是逐场恒等式。各行是在 \(x\) 的确定相对位置取值的同一有限轴规，故所有乘积的 Hölder、求和的 Minkowski 及 (117) 的确定卷积上界可直接用于新矩范数。于是 \(B^kE\)、\(B^{J+1}F\) 的归一化误差至多
\[
           C_{J,m}\big(r^{-1/2}+r\log(2r)/\sqrt\beta+\theta^{J+1}\big)
                         \le C_{\alpha,m}r^{-1/2}.
\]
对每个修正场 \(Z'=(B^kY)_{p,T}\)，\(1\le k\le J\)，(118)–(121) 同样给出
\[
 \begin{split}
   \sum_e\|Z'_e\|_m&\le C_{J,m}r\theta^k,\qquad
   \|\operatorname{div}Z'\|_m\le C_{J,m}r\theta^{k-1},\\
   \|(Z')^2S\|_m&\le C_{J,m}\left[
       w_r^2\theta^{2k-2}\log(2r)
          +\beta^{-1/2}\{\theta^{2k-1}\log(2r)+\theta^{2k}\}\right].
 \end{split}
\]
各处求和指标 \(e\) 按相对 \(x\) 的边编号。上述每个局部方向及导数估计只需对有限个固定阶矩使用 (16)。

最后按 \(P_y\) 的乘积 Haar 密度对 \((Z'S)^{l-1}\) 分部积分，\(l\) 为偶数。对每个固定 \(x\) 分部再取平均得到
\[
 \beta E|Z'S|^l
     =E[(\operatorname{div}Z'-\beta Z'\mathcal V)(Z'S)^{l-1}]
                       +(l-1)E[((Z')^2S)(Z'S)^{l-2}].
\]
新增项满足 \(\|\beta Z'\mathcal V\|_l\le C_{J,l}\epsilon r\theta^k\)。因而和原证明一样有 \(\|\sqrt\beta\, Z'S\|_l\le C_{\alpha,l}r^{-1/2}\)。将有限个修正代回，对 (19) 取条件 Jensen，得
\[
       \left\| E_{P_y}[\beta F_{p,T}^2\mid\mathcal E_p]
                                -\tfrac12\right\|_m\le C_{\alpha,m}/r.
\]
这里 \(w_r\le r^{-1}\) 因 \(\alpha<1/3\)。极化后对完整的有限维颜色矩阵同样成立。特征标的二阶型伴随不变，迹由 \(-\Delta\chi_\pi(1)=c_\pi\dim\pi\) 确定，一阶项在半单群上为零。故二阶期望贡献为 \(-c_\pi\dim\pi/(4\beta)\)，三阶余项由 (16) 的单面矩给 \(O_m(\beta^{-3/2})\)。这完成 (18)。没有将某个固定 \(y\) 上单个指定面的后验矩说成均匀小，实际得到的是任意一组给定平移面上的平均。

## 4　应用彩色盒及轨道核

把 POSTERIOR 第 2–3 节的 \(d_{p,\pi}\) 改为
\(\chi_\pi(U_p)-(\dim\pi-c_\pi\dim\pi/(4\beta))\)。该改变只影响条件协方差自动消去的确定项 \(z_0(y)\)。彩色盒按新半径 \(2r+4\) 排列，颜色数仍至多 \(C K\)。同一输出点 \(y\) 上，
\[
       v=d-\widetilde b,\qquad
       \widetilde b_{p,\pi}=E_{P_y}[d_{p,\pi}\mid\mathcal E_p],
       \qquad E_{P_y}\|\widetilde b\|^2\le C_G N\beta^{-2}r^{-2}.
\]
最后一步按所有面起点及六个取向应用 (18)，多算的面可删去。由真实后验的条件独立性，\(v\) 仍满足 POSTERIOR (9) 的逐点次高斯界。用其 (7)、(10)，此时
\[
         R_t(y)=2E_{P_y}[\xi\xi^*],\qquad
         \xi=\lambda B(y)v_{\rm shell}+E_t,\qquad
         v_{\rm shell}=\widetilde b .
\]
其迹至多为本页的 \(B(t)\)。由 (6) 和该页轨道核的混合导数界即得 (14)。条件协方差矩阵取 Schur 补即给 (15)。所有光滑有限格上可先对有界读数计算，再用条件二矩和有界的固定时刻核导数延至 \(L^2\)。核在每个固定有限格的正时刻有正下界。

## 5　全二范数收缩及方向曲率

令 \(F\) 为任意中心化规范不变的二范数读数。写 \(V=E|F|^2\)，\(\alpha_0=A+B\)。由条件方差和 (14)–(15) 可取
\[
 \begin{split}
          I(t)&\le \alpha_0(t)\,[V-w(t)],\\
          w(t)&\le\left[1-\exp\!\left(-\int_t^\infty\alpha_0(s)\,ds\right)\right] V
                    \le [1-e^{-\alpha_0(t)/(4c)}]V .               \tag{20}
 \end{split}
\]
因为 \(V-w\) 非减，其对数导至多为 \(\alpha_0\)，而 \(w(\infty)=0\)。这些不等式可对任意系数组合使用，因而是确定的整表半正定上界，无需为表的大小补乘常数。

对任何固定 \(0\le\eta<2/3\)，取 \(\eta<2\alpha<2/3\)，则
\[
      N e^{-4ct}\le\beta^{2+\eta}
       \quad\Longrightarrow\quad
    \frac{w(t)+I(t)}{V}\le C_{G,\alpha}\beta^{\eta-2\alpha}
                                  +o_R(\beta^{-J})                 \tag{21}
\]
对任意固定 \(J>0\) 成立，余项可按 \(J\) 选取。这里 \(\sigma>0\) 保证轨道核余项在该窗口的任意逆幂衰减。与有界绝对误差相比，(21) 可以直接在所有归一化低谱方向取上确界。

在同一窗口，(14) 给任意非零可见方向
\[
       -C_G\lambda\le H_F(t)\le C_G\lambda+\alpha_0(t)=o(1).
\]
若乘积群的 Ricci 下界为 \(\kappa_G>0\)，加权 Bochner 恒等式给
\(U_F(t)\ge\kappa_G-C_G\lambda-\alpha_0(t)\)。于是充分细时 \(I'/I\le-\kappa_G/2\)，整个大噪声尾段的导数衰减统一于所有方向。同时
\[
         \int_t^\infty [H_F(s)]_+ ds
                       \le C_G\lambda(t)/(2c)+\alpha_0(t)/(4c).
\]
这些结论在 \(I>0\) 处使用。若读数从一开始对观测图不可见，则 \(I=w=0\)，前面的收缩结论仍然成立。

## 6　对热半衰期的后果

对整格 \(N=L^4\) 的非零读数，\(t_*\) 表示 \(w(t_*)=V/2\) 的首次时间。由 (20)，
\[
     t_*\le \frac{4\log L-(2+2\alpha)\log\beta}{4c}+C_{G,\alpha}.
                                                                        \tag{22}
\]
选固定的加法常数使 \(\alpha_0(t)/(4c)<\log2\) 即可。对 [CURVATURE (23)](../grid-innovation/CURVATURE.md) 的同一真实物理块，\(b=\lfloor h/a\rfloor,\ D=C_0-C_b,\ V\ge C_b>0\)。将 \(V/2=\int_0^{t_*} I(s)ds\) 与 \(I(0)\le4\beta D/b^2\) 合并，得
\[
    \max_{0\le t\le t_*}\int_0^t(H_F-U_F-2c)(s)\,ds
       \ \ge\ \alpha\log\beta+
                 \log\!\left(\frac{b^2 V}{L^2D}\right)-C_{G,\alpha}.  \tag{23}
\]
这是任意 \(\alpha<1/3\) 的真实必要放大。固定 \(h,R\) 后 \(b/L\to h/R\)，本式保留了 \(V/D\) 的无量纲因子。它没有把附加噪声时间 \(t_*\) 当作物理传播时间。在较小的噪声区间，(14) 的共同费用 \(B(t)\) 可能很大，尚未给出到半衰期的充分上界。

