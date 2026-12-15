# 第 116 轮　从一张普通热圆追踪同一历史中的热秩纪录

本轮给出几项**条件充分判据**。在同一空间 \(u_n(4,8,32)\) 取 \(u_n=2^n u_0\)，\(K_n(t)\) 是圆长 \(tu_n\) 的全 Gauss 首能归零热迹。固定群、表示和十月 Wilson 历史。每个有限物理前缀先按原提取加细，再扩外盒。用共同四体积减法的正热谱、整数重数、换轴及 [#100 指定支撑相接口](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)。不同结果需要的附加引理在各页分别列出。**实际四维低温输入尚未验证。**

## 1　只用两个时间

写 \(A_n=K_n(1)\)，\(D_n=A_n-K_n(2)\)。[W1、W5、W27–W31](math_tools/handoffs/2026-12-15/physical-weak116/README.md) 给出以下结果。

* 只需在一条间隔有界的无穷层列上有 \(D_n=O(1)\)，所有层上就有 \(A_n=O(1)\)。反向由 \(0\le D_n\le A_n\) 即得。有界本身不足以启动。
* 假定 \(D_n/A_n\to0\)，并有一列 \(N_j\to\infty\) 使
  \[
      \lim_{B\to\infty}\limsup_j
             N_j^{-1}\#\{n<N_j:D_n>B\}=0.
  \]
  则有严格初值和指定相的共同正隙。可用 \(J_n\to0\) 替代第一条小量，其中 \(J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2)\)。这条路线不要求 \(X_n J_n\) 有界，不用下文的双长轴谱及复根比较。
* 若某一个固定有限物理盒已有 \(A_n^2D_n\le2^{-69}\)，加用 [#89 LINEAR](math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md) 的上游条件，则每个指定支撑相均有 \(u_n\Delta_\xi\ge3/2^{21}\)。另有只用 [#88 CUBIC](math_tools/handoffs/2026-12-13/physical-scale88/CUBIC.md) 的版本，见 W5。

## 2　允许热秩很高，区分偏大和偏小的热概率

对普通短圆的两张完整对径片，取联合密度的逐点平方根核 \(B_n\)，再作算子平方 \(\rho_n=B_n^2\)。令 \(p_{ni}\) 为其全体特征值，\(X_n=1/\sum_i p_{ni}^2\)，\(z_{ni}=X_np_{ni}-1\)。

在 [#115](math_tools/handoffs/2026-12-15/physical-scaling115/CLOSE.md) 的实表与 [R18](math_tools/handoffs/2026-12-15/physical-pos116/README.md) 的局部族前提下，假设
\[
            \sup_n X_n\sum_i p_{ni} z_{ni}^2<\infty .
\]
这等价于 \(\sup X_nJ_n<\infty\)，只用四、六次迹。若任一固定 \(r>0\) 满足
\[
       \liminf_{N\to\infty}\frac1{\log N}
          \sum_{n<N}\sum_i p_{ni}\,(z_{ni})_+^r=0 ,
\]
则有严格初值和指定相的共同正隙。内和可以只留一份最大热概率，或用 [S9–S11](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md) 的整数次核幂检验。关键是每次低能计数超过所有早层时，稍早的一层必有一份偏大至少固定比例的热概率。各次对应不同层。按纪录高度把费用相加，另用 [#108 P1](math_tools/handoffs/2026-12-14/physical-windcheck108/PRESSURE.md) 处理纪录增长很慢的分支。

[R1–R30](math_tools/handoffs/2026-12-15/physical-pos116/README.md) 还给了高热秩的两种检测方式。把 \(J_n\) 的长圆从 32 改为任意 \(T_n\to\infty\)，则 \(X_nJ_n(T_n)\) 全尾有界恰好等价于 \(A_n\) 全尾有界。若只允许 \([1,2]\) 中的有理时长，可用 R27–R30。正截面压强还迫使在一张固定形状上首级接触，或在伸长的空间上出现指数多的中间能级。

## 3　压力趋零的局部段

以下仍要求 \(X_nJ_n\) 有界，只有在压强 \(b_n=u_n^4P(\infty,u_n,u_n,u_n)\) 对选定子列及每一固定整数移位均趋零时取聚点。**全尾** \(b_n\to0\) 已由上轮处理。本节分析允许其余层有正峰的情况，不能把局部段直接当成整条历史。

1. [Z1–Z25](math_tools/handoffs/2026-12-15/physical-zero116/README.md) 在剩余谱中分离正能量 \(E=\operatorname{vol}(S)\nu\) 的纯体积项，全部可以在三维零动量中取走。[独核 ZR2](math_tools/handoffs/2026-12-15/physical-zreview116/README.md) 将其余所有根的下端提高到 \(c/S_2\)，其中 \(S_2\) 是第二长的空间边。ZR17–ZR19 给四个热时长的检验和层段计数。这里的下端属于剩余聚点。
2. [Z26–Z44](math_tools/handoffs/2026-12-15/physical-zero116/README.md) 保留双长轴读数中的一次项，以同一热时间上两种纵长的差消去它。若纵向质量平方测度非零，则其正谱底右侧有平方根密度下端。[ZE1–ZE42](math_tools/handoffs/2026-12-15/physical-zedge116/README.md) 给出了低于该谱底的离散质量重数整除律，含随纵长增长的动量窗。整除只用于严格低于谱底的倍数。上述结论没有排除非零测度。
3. 原迹二阶导数的零点原子、余谱中的纯体积项及纵向质量测度的谱底是三个不同量。只拿掉其中一个，不能将其余两个置零。

## 4　复算与限制

~~~sh
for part in spectra weak pos zero zreview zedge
do
  python3 -I -B "math_tools/handoffs/2026-12-15/physical-${part}116/check.py" || exit 1
done
~~~

发行包根另有统一的离线入口。脚本校验有限谱、常数、正多项式、复变公式的样本和计数反例。解析延拓、无限谱收敛、上游物理提取和指定相条件仍为纸面论证。没有新增四维生产链或改动旧有观测的统计事件。
