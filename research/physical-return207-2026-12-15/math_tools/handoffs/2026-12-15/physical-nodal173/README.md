# 第 173 轮　诺特路把有序括号并入平方

2026-12-17，ND1–63。沿 [第 168 轮共同输入](../physical-stride168/INPUT.md)，四维同长 \(L,\ 8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。基本 \(SU(2)\)，单位四元数，正边概率 Haar，反向取逆，每张正向面一次，实部为基本半迹。交换使用 [ES1](../physical-spin172/FRAME.md) 的空间半周期商格，两处两份四块联合。

## 传出结果

用 [NV39](../physical-stable172/FOUR.md) 的原场四次矩尾、[RT60–67](../physical-return171/SWAP.md) 的真实补偿流与局部力差、[RT83–95](../physical-return171/SMOOTH.md) 的真核比较作为上游。记 \(B=1+\log\beta\)。存在
\[
 D_*=L^3\beta^{-1/2}\exp[O(\sqrt{B\log B})]
          =L^3\beta^{-1/2+o(1)}
\]
使得原 (29) 与 [RT1](../physical-return171/MATCH.md) 的任意偶数份重配（固定中央色或各对独立抽色），对逐场有界、交换前两份取负的有限列 \(v\)，有
\[
 \langle v,T_n^m v\rangle
   \le C\big(e^{-c V/\beta^4}+m^{-\zeta}\big)\|v\|_\infty^2
                  \qquad (m\ge e^{C'D_*},\ \zeta>0).
\]
两份 \(e^{-m\mathcal H}\) 同样成立。常数不随份数和列数增长。因而对普通 S1 无界支同史硬号
\[
 \boxed{\ \log m_A\le C'D_*,\qquad
    \sup_{n\ {\rm 偶}}\big(\Gamma_m^{(n)}+
       \langle Jh,T_n^m Jh\rangle\big)
     \le C(e^{-cV/\beta^4}+m^{-\zeta})\quad(m\ge e^{C'D_*}).\ }
\]
前一项是辅助扩散首次四分之一失配，后一项只在所列晚时刻读取。若上游仅有单份任意阈值失败率，则 [ND60–61](RETURN.md) 保留对应误差。没有给单一总能壳谱隙，也未判定固定两份在 \(m_A\) 处能否失配。

## 增益来自哪几步

1. [固定壁的调和层估计](HARMONIC.md) ND1–10。三个横轴 Dirichlet、本轴 Neumann，法向源恰为切向散度。任一单面源在平行层的二范、四范有一致上端，梯度再除以 \(1+s\)。闭盒以 \(w=r/(1+\operatorname{dist}(\cdot,\partial C))\) 控制四次矩时，任意起始壁引出的剩余三次项只付对数。该条可单独供固定壁高斯计算使用。
2. [校正后的平方](NORMAL.md) ND11–21。在每只成功盒用 \(Fz=z+T^{-1}D_I^* B(z)\)，\(B_p(z)=\sum_{i<j}z_i\times z_j\) 按真实面序。做 \(F^{-1}R F\)，同一图用于两端。因 \(\delta(Fz)=\delta z\)，Maxwell 能与散度能仍各收一列符号线性和。含壁残差及四次余项的整盒费用 \(\le C\beta\)，盒宽 \(r\asymp\sqrt\beta\) 时对应每体积 \(C/\beta\)。这是小域上的逐场代数界，未作高斯替代。
3. [在任意旧壁下生成加权小图](FRAME.md) ND22–36。候选网移同时控制全部子盒的加权费，非零散度沿加权四范延续。每次细分的各轴比取 \(\exp[O(\sqrt{B\log B})]\)，实际在访总数 \(N\le V\beta^{-2}\exp[O(\sqrt{B\log B})]\)，例外在同一原律结算。
4. [由壁距决定角平均半径](KNIFE.md) ND37–50。严格内点平均半径为 \(1+\operatorname{dist}(x,\partial C)\)，所有壁点及末盒取一。相邻角差至多 \(C/\rho_x\)，候选刀在该点至多 \(C\rho_x\) 个相交。由 \(\sum_{e\in C}|(Fz)_e|^2/\rho_e\le C r\)，单盒变角二次费与整盒残费在每刀平均都只需 \(C\beta r\) 除以候选数。实际壁仅在字面切口固定宽处付 Gibbs 边缘上界。宽为 \(R\) 的当前长方体，按所有层 \(\sum r/R\le C(J+1)^{1/4}N^{3/4}\)。这一步也收下小盒和硬交换。
5. [固定输出与真实总作用](RETURN.md) ND51–63。校正只动成功盒非壁边，所有批次的 Gibbs 反向动作仍逐组。整盒修正的斜率按 \({\rm poly}(\beta)/L=o(1)\) 控制。先固定补能时间，再取上确界，多用一次导数。终点逐点撤规。路径、选规及半移只在试验向量中使用，原更新仍按每对同名边保持作用和。

## 离线复算与反查

从项目根运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-nodal173/check.py --lean
~~~

[脚本](check.py) 只用标准库、NumPy 及带参数时的本机只读 Mathlib 缓存，固定种子，无外网、无生产链、无输出文件。[Lean 补件](Audit.lean) 只核有限代数。[反查页](AUDIT.md) 记录 \(17/24\) 的非零壁项、反向混合质量和完整物理边界。原场四次尾、调和核估计、无界列、壳内分部及物理对应仍属纸面证明或列明的上游输入。
