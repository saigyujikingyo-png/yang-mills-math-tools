# 第 82 轮　多长的原 Wilson 热圆才能分辨中心通量

设固定紧连通群的李代数非阿贝尔简单，作用用固定忠实酉表示的归一实迹。保留站点的全部 Gauss 投影。三条空间周期按 \(L\ge M\ge l\ge4\) 排列，\(h=\beta^{-1/2}\to0\)，取 \(L=h^{-o(1)}\)。这里 \(h\) 是弱耦合参数。\(O_*\) 允许乘 \(L\) 及 \(1+|\log h|\) 的固定多项式，\(O(h^\infty)\) 表示对任意固定幂成立。

## 共同时间由中间周期和短周期决定

\(T\) 是除以真空首值的 Wilson 正转移。用三张中心缝 \(U_\eta\)，令
\[
 Y_n(\eta)=\operatorname{Tr}(U_\eta T^n),\qquad
 p_n(\eta)=Y_n(\eta)/\sum_{\zeta\in Z(G)^3} Y_n(\zeta).
\]
\(\nu(n,\eta)\) 只用每个中心特征的首值构造，定义见 [JUMPS (G13)–(G15)](math_tools/handoffs/2026-12-12/spatial-joint80/JUMPS.md)。第 81 轮给了含对数和体积多项式的充分时间。现在有
\[
 \boxed{\quad
 nh\ge C_G\sqrt{Ml(1+\log(L/M))}
 \quad\Longrightarrow\quad
 \frac{p_n(\eta)}{\nu(n,\eta)}=1+O(h^\infty)
       \quad\text{对所有整数 }n\text{ 及所有 }\eta .
 \quad} 
\]
当实际中心非平凡时，常数换成充分小的 \(c_G>0\) 并取反向时间不等式，检测中轴的任一非平凡特征便给一个失败例。因此这是全体标号同时读出的最优量级。立方盒所需步数为 \(L\sqrt\beta\) 量级。固定两条短边只拉长一条边时，额外因子为 \(\sqrt{1+\log(L/M)}\)。每个常数允许依赖固定度量。

[REST (R1)–(R8)](math_tools/handoffs/2026-12-12/spatial-horizon82/REST.md) 用原场同井两点的桥替换和真实复访，去掉对数格长费用。[THRESHOLD (R9)–(R12)](math_tools/handoffs/2026-12-12/spatial-horizon82/THRESHOLD.md) 给每个正标号的临界时长上下端，保留避开中心且恰好同作用的竞争路。[MIDDLE (R13)–(R18)](math_tools/handoffs/2026-12-12/spatial-horizon82/MIDDLE.md) 按势的大小分段计时，并把同一估计带回给定稀有标号后的真圆。[TAIL (R19)–(R25)](math_tools/handoffs/2026-12-12/spatial-horizon82/TAIL.md) 对中轴自身的零能行程给出
\[
   \sqrt{\frac{C_{\rm ad}}{Ml}}\, T_{*,M}
       =4\sqrt{\pi\log(L/M)}+O(1)
\]
和直到 \((\log(L/M))^{-3/2}\) 的端区修正。这个常数只用于中轴行程。

## 群、作用和分支

* [分支比较 (1614)–(1617)](math_tools/handoffs/2026-12-12/small-shape82/THEOREM.md) 对给定时长 \(\tau\) 和同一标号证明共环面上可取到全局最小作用。其余任一分支至少另付 \(c_G\tau/L^2\)，也至少另付 \(c_G V\tau/L^4\)，\(V=LMl\)。非平凡商群的交换子和断开稳定子分别处理。
* [UPPER (U17)](math_tools/handoffs/2026-12-12/small-bridge82/UPPER.md) 对 \(nh\) 在任一固定多项式与其倒数之间给 \(|-h\log Y_n-\mathcal I_\eta(nh)|=O_*(h^{2/3})\)。对非单位标号的真跳跃率相应有 \(-h\log r_\eta=S_\eta+O_*(h^{2/3})\)。[SHARP](math_tools/handoffs/2026-12-12/small-bridge82/SHARP.md) 在固定格的正则静态窗分析这个阶。[FACTOR (U30)](math_tools/handoffs/2026-12-12/small-bridge82/FACTOR.md) 给满阶 \(SU(N_c)\) 中心三元组的绝对前因子，含 \(N_c^2\) 份固定轨道。
* [单轴 (E47)](math_tools/handoffs/2026-12-12/small-coulomb82/LABEL.md) 对有中心的 \(B_r,C_r\) 给 \(T_-=T_+=T_i^\sharp\)，[APPROX](math_tools/handoffs/2026-12-12/small-coulomb82/APPROX.md) 提供双向计算。[EVEN](math_tools/handoffs/2026-12-12/small-coulomb82/EVEN.md) 记录 \(D_r\) 中可处理的特征及仍有两端差的情形。一般联合标号没有假定所有临界量相同。

## 复算与范围

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-horizon82/check.py
    OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py

第二条在独立包根目录运行。来源、归一和检验边界见 [审计](math_tools/handoffs/2026-12-12/spatial-horizon82/AUDIT.md)。本轮没有新增统计链。中心平凡时没有非单位标签。沿对数裸耦合的细化，本轮 \(aL\to0\)。正中心通量的分裂和物理局域真空的质量间隙仍须分开，本轮未给出后者的统一正下端。
