# 对原噪声计算的复核及一个不经长条的后验界

本页核对 [ORBIT](../grid-innovation/ORBIT.md)、[WILSON](../grid-innovation/WILSON.md)、[CURVATURE](../grid-innovation/CURVATURE.md) 的 (18)–(27)。本页公式用带字母的编号。另给只用任意原面集合指数矩和短盒比较的逐输出点证明，作为 [UNIFORM](UNIFORM.md) 前两段物理输入的独立备份。该备份的指数范围是原先的 \(1/80\)。

## 1　归一和极限

* 对 (18)，每条边热核按 \(\Delta/2\) 演化。在每个顶点框架求积后，具有悬端的支撑均消失。其余连通支撑至少四边。长四圈上各边不可约表示标签相同，四个维数因子由四次正交抵消，得到普通迹特征标而无额外维数因子。于是首项为 \(e^{-2ct}\)，下一谱层及更长支撑相对于首项的指数差至少为 \(\min(2(c'-c),c/2)\)。删点展开要对固定边求对数导数，再用面模型的加权 Poincaré 比较平方根密度。这样不会在全图最小密度上除总变差误差。
* 对 (19)，必须将同一谱层的共轭表示一起收取。不同几何面有只属一面的边，面间二阶项消失。普通特征标的 Haar 正交性给同面实内积。归一化对数按 \(a+b-d,d,a,b\) 的正正负负组合，故二阶交叉项系数为一。误差 \(N\lambda^3\) 在规定窗口为小量。
* 对 (20)–(22)，四维单位胞含 24 张几何面，每张面属于四个胞。单面均值为 \(g/4+O(\beta^{-1/80}\sqrt{\log\beta})\)，\(g=\dim G\)。好壳短盒的 \(r^{-4}\) 与坏壳概率均为 \(O(\beta^{-1/50})\)，比该均值误差小。条件 Jensen 后截到 \(C\log\beta\) 给 (21) 的二矩。两份原场的交叉项须在去掉保留指示后先作中心化指数矩估计。对两个交叉项分别用固定实参数后再用 Cauchy 即可。最后分母 \(\widehat p_m\) 只用于核平方积分转分子一范数，真实预测仍以真实边缘为分母。
* 对 (23)，记中介环境导数的总费用为 \(Q\le\beta D/4\)。空间键只被两步读到，两个端点和的空间推回给 \(4Q/b^2\)。一根时间键至多在六条空间键的平行运送中出现，一条空间键的运送有两个时间键，给 \(12Q/b^2\)。共 \(4\beta D/b^2\)。两道缝走向相反，端点搬运均为等距。原块可取 \(b=\lfloor h/a\rfloor\)，这个估计只需时间带不交。
* 对 (24)，\(m_t\) 的前向方程为 \(\partial_t m_t=\Delta m_t/2+\nabla\log\nu_t\cdot\nabla m_t\)，加权自伴生成元则为 \(\mathscr L_t=\Delta+\nabla\log\nu_t\cdot\nabla\)。加权 Bochner 后正好是 \(I'=I H_F-E|\mathscr L_t m_t|^2\)。Cauchy 用 \(I=-E\bar m_t\mathscr L_t m_t\) 得 \(U_F\ge I/w\)。曲率项用实际输出边缘，不能只用热核的对角 Hessian。
* 对 (25)–(26)，\(b/L\to h/R\) 且 \(e^{2cT}=L^2\beta^{-1-\eta/2}\)。与起点 \(4\beta D/b^2\) 相乘，方能得到必要的 \((\eta/2)\log\beta\)。在 [UNIFORM (23)](UNIFORM.md) 可用任意固定 \(\alpha<1/3\) 代替 \(\eta/2\)，同时保留 \(V/D\) 因子。

## 2　停止时间和常数

设 \(V=w(0)>0,\ w(t_\rho)=\rho V,\ 0<\rho<1\)。对任何 \(u(t)\le U_F(t)\)，
\[
    \frac{\beta}{b^2}\int_0^{t_\rho}e^{\int_0^t(H_F-u)}dt
       =\frac{\beta}{b^2 I(0)}
            \int_0^{t_\rho} I(t)e^{\int_0^t(U_F-u)}dt
       \ge\frac{(1-\rho)V}{4D}.                                    \tag{A1}
\]
若 \(u=0\)，再用 \(U_F\ge I/w\) 得
\[
     \frac{\beta}{b^2}\int_0^{t_\rho}e^{\int_0^t H_F}dt
         \ge\frac{V}{4D}\log(1/\rho).                               \tag{A2}
\]
因此若不减 \(I/w\)，把积分一直收到 \(w(T)/V\to0\) 会在每个 \(V/D\) 有正下界的序列上发散。CURVATURE 当前的 (27) 已改成半衰期。若只收 \(H_F\) 并以 \(K\) 为统一上端，(A2) 给出的块比值至少为 \(1+\log2/(4K)\)，相应物理常数为
\(\log(1+\log2/(4K))/(2h)\)，多簇时再除以簇数。若指数中还减去 \(I/w\)，(A1) 给该页的 \(1+1/(8K)\)。两者都是反向充分条件。参见 [CONTROL](CONTROL.md) 对推导这些上端所需原动力学的限制。

## 3　独立复核，任意面集到逐输出点的旧指数

沿用 [POSTERIOR 第 2–3 节](POSTERIOR.md)。在给定观测 \(Y_t=y\) 后用真实乘积核后验 \(P_y\)，有
\(D_{\rm KL}(P_y\Vert\mu)\le C N\epsilon\)，其中 \(\epsilon=e^{-ct/2}\) 比每个 \(\beta\) 逆幂都小。取任意 \(N\) 个不同的锚点 \(x\) 组成 \(\Lambda\)，以 \(E_*\) 表示独立均匀锚点与 \(P_y\) 的平均。盒宽参数取 \(r=\lfloor\beta^{1/200}\rfloor\)。令 \(A_p=\beta s_p,\ v=\beta^{-1/80}\sqrt{\log\beta}\)。

首先对任意确定面集 \(\mathcal P\) 有
\[
       E_\mu e^{\sum_{p\in\mathcal P} A_p/2}
                         \le e^{C_G|\mathcal P|}.                    \tag{A3}
\]
这是 [SKELETON (32)](../bulk-next58/SKELETON.md) 的站点反射单位胞证明。虽然该文使用基本三球，证明的第 2 节只需非负面缺额、给定两张站点切片后两半条件独立及面缺额在反射取逆下不变。[TUBES (1)](../coherent-tube/TUBES.md) 所用的 \(\log(Z_{\beta/2}/Z_\beta)\le C_G L^4\) 对固定忠实紧矩阵群也成立。下界先固定全格生成树，对剩余 \(3L^4+1\) 根边限制在半径 \(c/\sqrt\beta\) 的球，每边收 \(\beta^{-g/2}\) 量级的 Haar 体积。上界固定开时间链，保留 \(3L^3(L-1)\) 个电面逐层积分，每步收 \(C_G\beta^{-g/2}\)。两者计数差乘 \(\log\beta\) 至多为 \(C_G L^4\)。下文更精确的温度增量使用 [有限盒压力及能量](../../../../scalar/equilibrium_energy.md) 的均值估计。

固定取向和偏移 \(z\)，放在 \(x+z\) 的面彼此不同。展开高尾指示的指数矩积，由 (A3) 对每个子集给
\(\log E_\mu\exp(\sum_x{\bf1}_{A_{p(x+z)}>u})\le C_G N e^{-u/2}\)。
用相对熵变分得到
\[
             P_*\{A_{p(x+z)}>u\}\le C_G(e^{-u/2}+\epsilon).
                                                                    \tag{A4}
\]
由于 \(A_p\le2\beta\)，任意固定阶矩一致有界，截在足够大的 \(C\log\beta\) 后尾矩可小于任意给定逆幂。

单位四胞 \(C_x\) 的总面能记为 \(Z_x^*=\sum_{p\subset C_x}A_p\)。用同一站点反射证明，将胞因子改成 \(e^{u Z_x^*}\)，\(0<u<1/8\)，得
\[
    \log E_\mu e^{u\sum_{x\in\Lambda}Z_x^*}
       \le\frac{N}{L^4}\log\frac{Z_{\beta(1-4u)}}{Z_\beta}
       \le N[6g u+C_G(vu+u^2)].                                   \tag{A5}
\]
第二步把有限盒能量按 \(\beta'\in[\beta(1-4u),\beta]\) 积分，每顶点总缩放能为 \(3g/2+O_G(v)\)。用 \(u=v\) 及相对熵变分得 \(E_*Z_x^*\le6g+C_G v\)。

对同一胞的 24 个面用公共的盒外信息 \(\mathcal E_x\)，半宽 \(r\)，令
\(\widehat A_p=E_{P_y}[A_p\mid\mathcal E_x]\)。由 [pair53audit 第 2.1–2.2 节](../pair53audit/README.md)，若扩张两格后的面能和不超过 \(C(r+1)^4\beta^{1/50}\)，则外部可选好壳规范。用 (A4) 在所有相对偏移上求和再用 Markov，坏壳的 \(P_*\) 概率 \(O_G(\beta^{-1/50})\)。好壳上原条件均值均至少 \(g/4-C_G(r^{-4}+\beta^{-0.23})\)，新增盒内单边核只引起 \(O_G(\beta(r+1)^4\epsilon)\) 的变化。于是每一面的负偏差 \(E_*[g/4-\widehat A_p]_+\le C_G v\)。由于 (A5) 控制 24 个均值之和，且 \(24g/4=6g\)，也得到每一面的正偏差至多 \(C_G v\)。在 (A4) 的阈值处用条件 Jensen 控制超额平方，故
\[
            E_*|\widehat A_p-g/4|^2\le C_G v\log\beta .
\]
对单李群用 WILSON 第 1 节的特征标 Taylor 式及 (A4) 的三阶矩，即得
\[
      E_*\left|E_{P_y}\!\left[\chi_\pi(U_p)-\dim\pi+
                    \frac{c_\pi\dim\pi}{4\beta}\,\middle|\,\mathcal E_x
                        \right]\right|^2
                  \le C_G\beta^{-2-1/80}(\log\beta)^{3/2}.          \tag{A6}
\]
该界对每个固定 \(y\) 及任意确定锚点集成立。将其代入 POSTERIOR (7)、(9)、(10) 即可获得 [UNIFORM (14)–(20)](UNIFORM.md) 的旧指数版本，壳项改为 \(CN\lambda^2\beta^{-2-1/80}(\log\beta)^{3/2}\)。这里全程未调用长条联合矩或轴规多次修正。
