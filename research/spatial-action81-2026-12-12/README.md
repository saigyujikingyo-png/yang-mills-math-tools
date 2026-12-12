# 第 81 轮　原 Wilson 圆上三轴中心标签的起读时间

取固定紧连通群 \(G\)，李代数非阿贝尔简单，固定忠实酉表示下归一实迹的 Wilson 作用。设 \(h=\beta^{-1/2}\to0\)，三条空间整数边 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod_iL_i\)。\(P_*\) 是可取大的 \(1+L,1+|\log h|\) 多项式，\(O_*\) 允许乘这类因子。站点 Gauss 投影仍取全部，\(h\) 是弱耦合参数，本文的整数步数乘 \(h\) 是定时作用的时间。

令 \(p_n(\eta)\) 是全部三向真实中心缝在 \(n\) 步热圆上的归一标号分布，\(\nu\) 是 [第 80 轮 (G13)–(G15)](math_tools/handoffs/2026-12-12/spatial-joint80/JUMPS.md) 的有限中心群正跳跃律，速率 \(r_\eta\) 由真实主谱的对数给出。则

\[
 \boxed{\quad n\in\mathbb N,\quad n\ge P_*/h
       \ \Longrightarrow\quad
   p_n(\eta)/\nu(n,\eta)=1+O(e^{-c h^{-1/3}})
                     \quad\text{每一 }\eta\in Z(G)^3 .\quad}
\]
尤其在任意多项式时长带里，非单位标号直接读出 \(nr_\eta\) 到同阶相对误差。时间上端从旧 \(P_*h^{-47/30}\) 缩至 \(P_*/h\)。有非平凡中心时，所有固定幂更短的时间都无法统一做到。若比较有限中心覆盖上的两份作用，Hessian 配平后任一标号的提升率之和相对误差为 \(O_*(h)\)，若价格差从 \(2r\) 次起则为 \(O_*(h^{2r-3})\)。

## 哪些量有更精确的结论

* [ACTION (A1)–(A9)](math_tools/handoffs/2026-12-12/spatial-action81/ACTION.md) 与 [随动高斯桥 (W4)](math_tools/handoffs/2026-12-12/small-bridge81/MARKOV.md) 给任一 \(\tau=nh\in[P_0^{-1},P_0]\) 上的真实扭转迹
\[
   \mathcal I_\eta(\tau)-O_*(h^{1/8})\le -h\log\operatorname{Tr}(U_\eta T^n)
      \le\mathcal I_\eta(\tau)+O_*(h^{2/3}).
\]
这里 \(P_0\) 为任意固定的空间及对数多项式，\(T\) 已除真空首值。\(\mathcal I\) 是平坦表规商上的动能加协变频率差积分，末端可整体作规变。[所有平坦分支](math_tools/handoffs/2026-12-12/small-shape81/README.md) 给仿射环面、保速、极小路和格修正。[桥的明示误差](math_tools/handoffs/2026-12-12/small-bridge81/SCALE.md) 将其中正迹下端扩至 \(h^{-2}\ge C L^9\)。对时间变化的二次型，另有 [行列式误差的达到例](math_tools/handoffs/2026-12-12/small-bridge81/DEFECT.md)。
* [PULSES (A10)–(A17)](math_tools/handoffs/2026-12-12/spatial-action81/PULSES.md) 给非平凡特征权 \(1-\operatorname{Re}\chi\) 的必要门槛。按最小作用选轴，同值先选最长定时 \(T_*\)，\(nh\le(1-h^\alpha)T_*\) 时真读数除以一阶分裂项至少为 \(\exp(h^{3\alpha-1}/P_*)\)，\(0<\alpha<2/9\)。[单特征的充分门槛](math_tools/handoffs/2026-12-12/small-coulomb81/README.md) 为 \(2T_{\rm req}\)，其中 \(T_{\rm req}=S\max_i(T_i/S_i)\)，若干类型有更小倍数。特别 \(A_r\) 型可取 \((1+h^\sigma)T_*\)，\(0<\sigma<1/30\)。领先作用到平台的时间另见 [CRITICAL](math_tools/handoffs/2026-12-12/small-coulomb81/CRITICAL.md)。
* [LOCAL (A18)–(A23)](math_tools/handoffs/2026-12-12/spatial-action81/LOCAL.md) 从给定每条缝的真实圆证明，任一多项式时长内所有单步价的最大值有全阶 \(O_*(1)\) 矩。长窗允许调整时间键，短窗反而固定时间键。
* [RETURN (A24)–(A31)](math_tools/handoffs/2026-12-12/spatial-action81/RETURN.md) 是上框的证明。给定扭转后，\(P_*/h\) 长的空窗很少见。在同一井两次访问之间替换内部桥，保留外部和最终扭转。按实际换井次数计费，最后只需一次真实长圆定标。实数时长沿用原来更长的门槛。
* [COVER (A32)–(A33)](math_tools/handoffs/2026-12-12/spatial-action81/COVER.md) 给跨作用误差。合格磁面与电面的提升需保留全部末规变。非环面分支对单轴下界有额外 \(c_G/L\) 的势代价，因而单位标号、单轴标号与特征权有更短的比较窗口。多轴联合权从 \(P_*/h\) 起比较。路径律全变差的结论只延伸到 \(P_*/h\) 的固定倍数。

## 适用边界与复算

有非平凡中心时，三轴绕圈可以区分有限盒中的不同电通量。中心平凡时仍有平坦表和原步价结论。按裸耦合的对数尺度，本稿的小盒在物理单位下趋于零。离克雷目标还缺固定物理尺度、去空间截止和扩盒后的共同局域动力学估计。第 265 阶段的指定亲和度也没有因本轮中心读数而得到上端。

历史约定见 [van Baal 的小盒作用计算](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB264_548.pdf) 与 [van Baal 和 Koller 的环面电通量](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf)。这里的起读时间、正路径比较与提升精度由本轮推导给出。复查 [共享 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707) 时最后可见 ETD44-NVLB，没有把其候选动力学条件作为已证事实。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-action81/check.py
    OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py

[主脚本](math_tools/handoffs/2026-12-12/spatial-action81/check.py) 用八态正核逐路径计数检验 80 份带扭转的首返分解，另核 145112 个根序列、682172 个折叠角表、161 份缩窗参数以及三种非环面 \(SO(3)\) 盒。有限枚举含整数恒等式和浮点交叉，仅作推导检查。本轮没有新增统计链。
