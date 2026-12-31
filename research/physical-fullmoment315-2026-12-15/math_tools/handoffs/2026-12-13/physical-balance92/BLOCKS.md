# 正转移的隐藏分量必须在对角块付费

本页用单片标签。两端规则相同，条件于各自整片独立生成。取
[POSITIVE (10)](POSITIVE.md) 中的增广正根 \(A=USU^*\)，
\(E_i\) 为标签 \(i\) 的坐标投影，\(u_i\in\operatorname{ran}E_i\)
为条件边缘密度平方根，\(J\) 的各列为 \(u_i\)。记
\[
 M_i=A^{1/2}E_i A^{1/2},\quad b_i=A^{1/2}u_i,\quad
 N_i=M_i-b_i b_i^*\succeq0 .
\]
这些算子均为 Hilbert–Schmidt，\(A\) 的迹是否有限对此没有影响。
作两个不同的 Gram
\[
 B_{ij}=b_i^*b_j,\qquad p_{ij}=\operatorname{Tr}M_iM_j .
\]
一个是压缩根，另一个是端点联合律。

## 1　必要条件

记 \(\delta_i=p_{ii}-B_{ii}^2\)。则 \(\delta_i\ge\|N_i\|_{HS}^2\)，
并且
\[
  0\le p_{ij}-B_{ij}^2
      \le \sqrt{p_{ii}\delta_j}+\sqrt{p_{jj}\delta_i}.                  \tag{15}
\]
只需将差写成 \(\operatorname{Tr}(M_i N_j)+\operatorname{Tr}(N_i b_j b_j^*)\)。
所有对角块若都取满，所有块都取满。对角块限制源于完整算子正性，
单看报告根本身正半定不足以推出 (15)。

实际还可给每个 \(j\) 引入正半定矩阵
\(T_j=J^* A(E_j-u_j u_j^*)A J\)。若候选首根上端为 \(l\)，则
\[
 \sum_j T_j\preceq l B-B^2,\qquad
 H_{ij}=p_{ij}-B_{ij}^2-(T_j)_{ii}-(T_i)_{jj}
           =\operatorname{Tr}(N_iN_j),\qquad
 H\succeq [\operatorname{Tr}(B^\dagger T_i B^\dagger T_j)]_{ij}.        \tag{16}
\]
第一项来自 \(A^2\preceq l A\)，第二项逐块展开。
第三项把每个 \(N_i\) 压到所有 \(b_j\) 的张成空间，去掉同一正交投影
只会减少 Hilbert–Schmidt Gram。其压缩在等距标架中的矩阵为
\(B^{\dagger/2}T_i B^{\dagger/2}\)。\(T_i\) 还消掉 \(B\) 的核。
这里 \(H\) 每项非负，最后一个差只声称半正定。联合搜索 (16) 不再是单个线性规划。

## 2　同一四标签的严格改进

保留 [POSITIVE 第 3 节](POSITIVE.md) 的全部输入，包括预算 \(c\)、权 \(W\)
和 \(\tau\)，记 \(l_*=(38/5)/\sqrt{72}\)。仅用 (15) 即有
\[
                      \|S\|_{\rm op}> l_*+1/20000 .                   \tag{17}
\]
证明。设至多为 \(l_*+\varepsilon\)，令 \(e_{ij}=B_{ij}/\sqrt{p_{ij}}\)，
\(v_{ij}=W_{ij}/\sqrt{p_{ij}}\)。逐格最小值的差满足
\[
 v e-\tau\log e-\phi_\tau(v)\ \ge\
 \tfrac{\tau}{2}(e-e_*)^2+(\tau-v)_+(1-e),
 \quad e_*=\min(1,\tau/v).
\]
这是 \(0<e\le1\) 上的二阶导数下界。总和乘 \(p\) 后至多为 \(\varepsilon\)，
因为 KL 费用有上端且对偶权可行。以四点均值记 \(\operatorname{av}\)，令
\(j=i+2\bmod4,\ t_i=\sqrt{72\delta_i}\)，对角的 \(v\) 为
\(v_0=(1-\gamma)\sqrt{72}/12\)。故
\[
 \operatorname{av} t_i^2\le {36\varepsilon\over\tau-v_0},\qquad
 \operatorname{av}(e_{ij}-4/5)^2\le {36\varepsilon\over\tau}.
\]
由 (15)，平均 \(1-e_{ij}^2\) 至多为 \(6\operatorname{av} t_i\)。
代入得必要不等式
\[
 {9\over25}-{8\over5}\sqrt{36\varepsilon/\tau}
     -36\varepsilon/\tau\le 6\sqrt{36\varepsilon/(\tau-v_0)}.
\]
在 \(\varepsilon=1/20000\) 左边大于 .298，右边小于 .297，矛盾。
此例说明正根压缩仍丢掉了可定量恢复的原场信息。
高分辨率时 \(p_{ii}\) 可能过小，实际使用可在多种较粗分组上另建这些约束，
各自必须沿用相应分组的真实条件费用，不能沿用细标签的小费用。

## 3　同时给任意粗细分组与真实厚带

粗组直接由细表合并时甚至不用另估信息。若 \(I\) 为一组标签，
\(p_i=\sum_j p_{ij}\)，则
\[
 E_I=\sum_{i\in I} E_i,\qquad
 u_I=\sum_{i\in I}\sqrt{p_i/p_I}\,u_i .
\]
所以在共同未知 \(B\) 上令
\(B_{IJ}=\sum_{i\in I,j\in J}\sqrt{p_i p_j/(p_I p_J)}\,B_{ij}\)，
\(p_{IJ}=\sum_{i\in I,j\in J}p_{ij}\)，就能直接检查 (15)。
两个集合甚至可以重叠，因只用到各自的 \(M_I,N_I\)。
更一般可替换 \(u_I\) 为该组中任意固定单位线性组合，复数组合时
\(B_{IJ}^2\) 改为 \(|B_{IJ}|^2\)。这一做法在细表只付一次 KL 费用，
无需假设保留粗标签后条件费用不变。

对读取两条臂的真实厚带，用 (13) 的同侧独立生长参考量 \(p^0,B^0\)
检 (15)–(16)。它与原表逐端边缘相同。可把两表误差合收一笔
\[
 \|B-B^0\|_{HS}^2+\sum_{ij}\left(\sqrt{p_{ij}-|B_{ij}|^2}
              -\sqrt{p^0_{ij}-|B^0_{ij}|^2}\right)^2\le e_h^2 .          \tag{18}
\]
在每个细块中先投到二维端的固定乘积方向 \(u_i\otimes u_j\)，
再对正交余项取范数的逆三角即可。这里 \(u_i\) 在两表中相同。
任意多组合共享同一对未知表。真实 KL 约束仍写在 \(p,B\) 上。
