# 固定物理带宽，最优读数精确恢复谱底

## 1　允许在原平移词空间内选取试验

保持[极限次序及记号](LIMIT.md)，令 \(H_K\) 是[相邻试验 (3)](PACKING.md)的最优共同命中率。对每个 \(b>0\) 有
\[
 \max\{1/b,\sqrt{2\Delta/\pi}\}
 \ \le\ \liminf_q H_K(G)/\epsilon
 \ \le\ \limsup_q H_K(G)/\epsilon
 \ \le\ (\operatorname{tr}\sqrt{\mathcal G_b}/b)^2 .                 \tag{10}
\]
因此
\[
 \boxed{\displaystyle
 \lim_{b\to\infty}\limsup_{q\to\infty}\frac{\sqrt T}{R}H_K(G)
 =\lim_{b\to\infty}\liminf_{q\to\infty}\frac{\sqrt T}{R}H_K(G)
 =\sqrt{\frac{2\Delta}{\pi}}.}                                      \tag{11}
\]
把 \(H_K(G)\) 换成 \((\operatorname{tr}\sqrt G/K)^2\) 也相同。只需上证命中率的普适限制时，无须求解优化。只需证明正隙时，有相对正命中率的任意合法下界即可。

上端由 (2)、(6) 给出。共同盲猜 \(A_j=I/K\) 支付 \(1/b\)。下证另一项。设 \(\Delta>0\)，取任意一列概率权 \(w_j\)，记 \(W=\operatorname{diag}(w)\)，把 \([0,b]\) 等分成 m 个小段，每个位置 \(s_j=jb/K\) 落入一段。取一列子列使下极限达到，权测度在每个段内按各自闭包弱收敛，允许分界点分属两段。记各极限为 \(\sigma_i\)，质量之和为 1。

将 \(VW\) 在输入端限制到每段的归一常向量，迹范数只能减小。除以 \(\sqrt\epsilon\)，由[极限式 (7)](LIMIT.md)的 Gram 一致逼近，所得 m 列的 Gram 收敛到下列 \(L^2(\mathbb R)\) 向量的 Gram，
\[
   h_i=(b/m)^{-1/2}\int_{I_i}g_s\,d\sigma_i(s),\quad
   g_s(x)=(2\Delta/\pi)^{1/4}e^{-\Delta(x-s)^2}.
\]
确实每段位置数乘 \(\epsilon\) 趋于 \(b/m\)，且
\(\langle g_s,g_t\rangle=e^{-\Delta(s-t)^2/2}\)。
有限 m 的迹范数连续。取每段的归一指示函数作正交试列，迹范数至少为
\[
    \sum_i\frac{m}{b}
       \int_{I_i}\!\int_{I_i}g_s(x)\,dx\,d\sigma_i(s)
             \ge(2\Delta/\pi)^{1/4}e^{-\Delta b^2/m^2}.
\]
下端与子列如何选无关。m 任意，故即便取每个 q 的最小化权也成立。平方得到 (10)。这一方向给出了所有正隙的必要读数，不要求在原片上存在可见的稳定粒子。

## 2　真正可交给局域试词的两个门槛

在同一布局和尺度上，若仅有下端 \(\alpha_{q,b}\)，先在每一固定 q、b 下取原有限格迭代上极限也足够。每份试验都必须满足 (1)，或其配对残差在固定 q 的原极限消失。可随 q、b 换试验。置 \(\eta_b=\limsup_q\sqrt T\,\alpha_{q,b}/R\)。

* **一个有限 b 已够。** 若 \(\eta_b>1/b\)，则有正隙。由 (4)、(7) 立得
\[
        \Delta\ge\frac{6}{b^2}(\sqrt{b\eta_b}-1)_+^2.                 \tag{12}
\]
这里 \(1/b\) 不可删。更精确的上端可用 (6) 的高斯积分算子。该上端随 \(\Delta\) 非减，因为额外的高斯衰减是对角相位共轭后的平均，有限矩阵的平方根迹凹，再取 (6) 的极限即可。
* **任意长的有限段。** 若 \(\limsup_{b\to\infty}\eta_b\ge c>0\)，则
\[
                          \Delta\ge\pi c^2/2 .                       \tag{13}
\]
[上轮的带增量](../corner-team/seed10-explore.md)是特例，固定 R 的旧系数 1 提高到 \(\pi/2\)。只需相邻 \(O_b(\sqrt T/R)\) 个位置。若有整个圆的协变分配，同一试验可对每个 b 复用。若试验本身依赖 b，则须明确给出无界 b 子列。\(e^{-\Delta(s-t)^2/2}\) 的高斯模型对各小带直接作位置读取，命中率为 \(\operatorname{erf}(\sqrt{\Delta/2}\,\epsilon)\)，达到 (13) 的极限。对全体局部编码不主张总能达到。

(11) 与 (13) 解决不同问题。在已知所有长时平移 Gram 后优化命中率是谱底的等价读数。要从原作用得到独立贡献，应直接证 (1) 下的试验下端、(5) 的成本和有向响应，或只用局部场、反射与几何的其他不等式。若通过已假设指数衰减来确定命中率，则没有推进原目标。

## 3　可严格审核的有限高斯上端

候选上限 \(m\ge0\) 下，以 \([-b/2,b/2]\) 表示区间。中心化展开
\[
 e^{-m(s-t)^2/2}=\sum_{n\ge0}h_n(s)h_n(t),\qquad
 h_n(s)=e^{-m s^2/2}(\sqrt m\,s)^n/\sqrt{n!}.
\]
于是令 \(a=mb^2/4\)，有
\[
 \operatorname{tr}\sqrt{\mathcal G_b(m)}/\sqrt b
 \le\sum_{n\ge0}\sqrt{\frac{a^n}{(2n+1)n!}} .                     \tag{14}
\]
右侧用 \(e^{-ms^2}\le1\) 略有损失，但对小 a 的一阶
\(1+\sqrt{a/3}+O(a)\) 正确。留到 n=N 后，下一项起的比值至多
\(\sqrt{a/(N+2)}\)。用有理平方根包络就能严格否证给定 m。

更强的有限校验可对前 \(N+1\) 列只付一次联合迹范数。其 Gram \(Q_{ij}\) 除以 b，奇总次为零，偶总次为
\[
 Q_{ij}=\frac{a^{(i+j)/2}}{\sqrt{i!j!}}
      \int_0^1 x^{i+j}e^{-a x^2}dx .
\]
对每个 X 正定，\(\operatorname{tr}\sqrt Q\le\operatorname{tr}(X+X^{-1}Q)/2\)。取对角 X 时剩下前列各自范数之和，平方根内按偶阶 Taylor 上包络即可。随包程序采用此对角上端，所有判别比较使用分数。尾仍按 (14)。这些是从命中率下端向谱底传值的界，没有填入任何未测的 Wilson 命中率。
