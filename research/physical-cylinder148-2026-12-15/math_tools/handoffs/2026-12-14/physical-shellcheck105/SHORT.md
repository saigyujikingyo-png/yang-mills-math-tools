# 固定矩阵窗的另一条证明

可直接复核 [WINDOW §1](WINDOW.md) 的**逐电型**结论而不使用路径空间、非正规谱扰动和精确全长幂迹。输入仍为 [本稿 LIFT (2)、(9)](LIFT.md)、[同标失败 (24)、(25)](RATE.md) 及 [固定表示矩 (26)](WINDOW.md)。沿用 [PATH (10)、(18)](PATH.md) 两个有限群公式。本页只处理矩阵单位固定窗，不能替代该稿的较大 \(uE\) 窗。

## 1　小读锥在带电缝圆上的上端

任意 \(L\ge4,\ z\in\mathcal Z\)，[LIFT (3)](LIFT.md) 可加强为
\[
                         \mu_L^z(\mathcal G_z^c)\le L\,\mathfrak e .
                                                                    \tag{29}
\]
这里依旧只需估普通四段圆上的概率。

取一项几何见证。它连同全读锥放得下一条两单位弧，选整数端点使见证位于弧内部。按 [覆盖场 (1)](LIFT.md) 从该弧起点重新选基本时间区间。跨过原闭合处的初始部分会在每一层乘 \(Z_z\)。变量底测度不变，核因子与该处的见证均按覆盖格读取。时间平移是整数单位，故粗细根及半开胞同步平移。每种见证在共同中心切口平移下不变，改选某个时间副本亦无影响。这样该弧内用的是普通原步和局部种子，电缝只在余弧末端。若 \(J\) 为这条两单位弧插入见证的核，则
\[
 \begin{split}
   \mu_L^z(\text{见证})
       &=\operatorname{Tr}(J Q^{L-2}U_z)\\
       &\le\|J\|_2\,\|Q^{L-2}U_z\|_2
        \le H^C\sqrt{K_N(4)\Pr_4^1(\text{同一见证})} .
 \end{split}
\]
取并求和就是 (29)。不要求任何带电缝配分有正比例下端。

由 (2)、(9)，去掉两边的几何检验，一侧付 (29)，另一侧至多付 \(|P|\) 倍普通圆坏质量。对于 \(z\in S_f\)，有
\[
 \left|\operatorname{Tr}(R_f^L U_z)
  -\operatorname{Tr}(\widehat R^L U_{a_z}\Pi_{P_f}\Pi_{P_0})\right|
                          \le L\,\mathfrak e .                     \tag{30}
\]
多出的 \(\Pi_{P_0}\) 先在保留的普通圆精确平均，使用 \(I_a=I_{a\pi(w)}\)。这个等式由 [PATH §4](PATH.md) 的切口换元证明，只用普通全塔，与路径平方无关。式 (30) 左边的 \(U_z\) 作用于原空间，右边的 \(U_{a_z}\) 作用于有限群坐标。

对 \(z\) 在 \(S_f\) 上作 \(\overline{\chi(z)}\) 加权平均，用 \(\xi=\chi|_{S_f}\) 得
\[
       \left|\operatorname{Tr}(R_f^L|_{\mathscr X_\xi})
         -\operatorname{Tr}(\widehat R^L D_{f,\chi})\right|
                            \le L\,\mathfrak e .                   \tag{31}
\]
这一步只用有限和。不能按扭曲测度除以自己的迹后再作平均。

## 2　用半时长的块行取得真实字符矩

为避免除二后出现奇数幂，取 \(m_4\) 为不小于 \((c_GH)^{1/3}\) 的首个四的倍数。对 \(L=jm_4\)，\(k=L/2\) 偶，置
\[
  A=Q^k,\quad B=\bigoplus_{f\in\mathcal C} R_f^k,\quad
                 D=(R_f^{k/2})_{f\in\mathcal C}
\]
其中 \(D\) 表块行。即使 \(k/2\) 是奇数，\(R_f\) 自伴，\(DD^*=\sum R_f^k\)，不同块的 Hilbert–Schmidt 平方仍为 \(\operatorname{Tr}(R_f^kR_g^k)\)。故 [SPLIT (31)](../physical-segments105/SPLIT.md) 直接给
\[
          \|A-DD^*\|_2^2+\|B-D^*D\|_2^2\le \eta_L .
\]
\(D\) 与 \(\mathcal Z\) 的两个作用交织。把各项限制到 \(\chi\) 后，\(DD^*\) 和 \(D^*D\) 的 Hilbert–Schmidt 范数相等。由三角不等式
\[
       \big|\|A|_\chi\|_2-\|B|_\chi\|_2\big|\le\sqrt{2\eta_L}.
\]
两范数都不超过 \(\sqrt{K_N(L)}\)。乘以和并按每个 \(\mathcal Z\) 轨道只取一份代表，得
\[
 \left|\operatorname{Tr}(Q^L|_{\mathscr X_\chi})
       -\sum_{[f]\in\mathcal C/\mathcal Z}
                 \operatorname{Tr}(R_f^L|_{\mathscr X_{\chi|S_f}})\right|
                \le 2\sqrt{2K_N(L)\eta_L}.                        \tag{32}
\]
每轨道只有一个限制块，由 [PATH §6](PATH.md) 的显式坐标 \(v_{zf}=\chi(z)^{-1}U_z v_f\) 得。这里把 Hilbert–Schmidt 范数相加减以后再平方，未把它直接当成迹范数。

## 3　同一组在所有电型上配对

定义
\[
       X_\chi=Q^{m_4}|_{\mathscr X_\chi},\qquad
       Y_\chi=\bigoplus_{[f]\in\mathcal C/\mathcal Z}
                           \widehat R^{m_4} D_{f,\chi}.
\]
两者正半定、收缩。由 [TRANSFER (23)](../physical-segments105/TRANSFER.md) 得 \(K_N(m_4)=O(1)\)。\(\widehat R\) 的每条路径只计部分置换，故 \(\operatorname{Tr}\widehat R^{m_4}\le |P|K_N(m_4)\)。由 (31)、(32)、[RATE (24)、(25)](RATE.md) 得
\[
 \sum_\chi\operatorname{Tr}(X_\chi+Y_\chi)\le C,\qquad
 |\operatorname{Tr}X_\chi^j-\operatorname{Tr}Y_\chi^j|
   \le e^{-c\sqrt H}
   \quad(2k_*\le jm_4\le H).
                                                                    \tag{33}
\]
在 (26) 的证明中使用 \(m_4\) 同样成立，因只用其偶性与 \(m_4/(c_GH)^{1/3}\to1\)。

取 \(\delta<e^{-A}\)，在所有电型的两列正根**合并后**作 [WINDOW §4](WINDOW.md) 的滤波划分。总根数上端用 (33) 的第一式，\(J>2C/\delta+1\) 固定。对任一含 \(\ge\delta\) 根的小组 \(D\)，同一个多项式 \(p_D\) 在每个 \(\chi\) 上分别代入 (33)。各组外根都已被消去，组内每项相对 \(p_D(z_0)\) 趋于一，\(z_0\ge\delta\) 可来自任何一个电型。于是组内每个 \(\chi\) 的两列根数同时相等。每份辅助重数空间的根在各 \(Y_\chi\) 中恰有 (18) 的 \(c_{\chi,\alpha}\) 个副本。逐字符配对，再合回每一份辅助根，就得到同一个组内的全部电型和 \(e^{-c_A\sqrt H}\) 直径。取对数和物理限序按 [WINDOW §4](WINDOW.md)。

此法还表明，只用普通投影与群平均取得最低簇时，路径空间不是必要输入。相反，若用 (33) 试读固定 \(uE\le b\)，阈值需取至 \(e^{-bm_4}\)，上面的 \(J\) 不再固定。较大窗依赖 [PATH (11)](PATH.md) 的算子比较。
