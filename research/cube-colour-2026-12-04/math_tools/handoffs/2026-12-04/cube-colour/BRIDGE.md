# 给全部缓冲剪切的双边条件配对

仍用中央 \(x\) 边的棋盘色和完整未标记外部 \(\mathcal O\)，其中包含两个已定时间端点和所选旧空间前缀。对源表 \(f_i\)（可取同盒真空 \(P^{j_i}M\)）记
\[
 Z_c=(u_c-E_{\mathcal O}u_c)(u'_c-E_{\mathcal O}u'_c),\qquad
 v_c=E_{\mathcal O}|Z_c|^2=s_c s'_c,\qquad
 r_{ci}=E_{\mathcal O}[\overline{Z_c}f_i].
\]
与 [立方体表](CUBE.md) 使用同一棋盘，给定 \(\mathcal O\) 各 \(Z_c\) 正交，\(v_c\ge c_\beta^2\)。令端点与过去的时间步长为 \(m\ge1\)。条件 Bessel 不等式及条件方差的单调性给出一个可直接测的同源矩阵下端
\[
 E\sum_c r_c^*r_c/v_c
 \ \preceq\ E\,\operatorname{Cov}(f\mid\mathcal O)
 \ \preceq\ E\,\operatorname{Cov}(f\mid\mathcal F_0)
 \ \preceq\ \big[\langle f_i,(I-P^{2m})f_j\rangle\big]_{ij}.
\]
这里 \(\mathcal F_0\) 包含距中央 \(m\) 格的过去片，最后一步在平稳时间真空中使用。对普通热圆，前三项沿用同一热圆条件律，最后一项需用该圆自身前臂的条件方差。右上成本的对角化来自真实条件律，可并用相邻或全空间立方体。若要读空间净增量，可将左端的 \(f_i\) 改为 \(P_1f_i\)，此时 \(E\operatorname{Cov}(P_1f\mid\mathcal F_0)\) 恰是新增 Gram。原 \(Z_c\) 中的条件均值含时间钉，试词在新带上的可测性须单独核实。

每对边先把其余标记边条件平均。固定 \(\mathcal O\)，两根边各独立抽两次，得到四个组合，对条件波取混合差 \(\delta_e\delta_{e'}m_i\)。由交换两次抽样的符号对称，
\[
 r_{ci}=\tfrac14 E_{\mathcal O}\big[(\delta_e\delta_{e'}m_i)
                         (u(e_1)-u(e_2))(u'(e'_1)-u'(e'_2))\big].
\]
给定中央场后，构造 \(P^{j_i}M\) 的传播臂与条件得分的涨落须独立。估 \(r_c^*r_c\) 要在同一 \(\mathcal O\) 下用两次条件独立重复的交乘，按整个时间表保留符号。\(v_c\) 可由两根原单边热浴的条件二矩计算。若不求倒数，因 \(v_c\le1\)，直接用 \(\sum_c E r_c^*r_c\) 也是严格的较弱下端。可先在固定最弱方向 \(c_\star\) 单独验收，用同一方向真实两臂范数作分母。要认证全部时间方向，须覆盖整个矩阵相对同一分母的最小广义特征值。

这条原场行覆盖真正的全缓冲源，其分子大小仍需测量或动力学证明。已有六格帧保留了 \(P-2M\) 的空间线性响应与镜像费用，没有记录固定 \(\mathcal O\) 的两次独立条件混合差。
