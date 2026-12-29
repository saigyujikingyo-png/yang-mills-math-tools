# 第 276 轮　两向小窗的统一宽度与矩形开洞

2026-12-29，式号 CLR。[同一原场的两张表](math_tools/handoffs/2026-12-15/physical-clearance276/Patch.md) · [开洞与两端奇异性](math_tools/handoffs/2026-12-15/physical-clearance276/Hole.md) · [有限核验](math_tools/handoffs/2026-12-15/physical-clearance276/check.py) · [Lean](math_tools/handoffs/2026-12-15/physical-clearance276/Audit.lean) · [接口和范围](math_tools/handoffs/2026-12-15/physical-clearance276/INPUT.md)

[第 275 轮](math_tools/handoffs/2026-12-15/physical-gallerygate275/README.md) 证明了每一行分别有自己的局部通过尺度。现在让行号也变动。**在整块矩形上要求共同的正宽度，横着查与竖着查几乎处处等价。** 由此识别 [第 270 轮](math_tools/handoffs/2026-12-15/physical-marquetry270/README.md) 任意细分得到的热步，给出同一原型的确切限制域。每行各给宽度与全框共用宽度的质量差，若非零，必有两个相反的奇异端点。

## 1　范围及记号

同一指定相传递与裸史，普通四维各向同性基本表示 \(SU(2)\) Wilson，正键概率 Haar，每正面一次，时间键真积分，Gauss 普通迹保留动量、扇区与重数。沿 [GLR](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 的 S1 全尾有界支，标准空间 \(4,8,32\) 上单位热概率 \(p_i\) 给 \(X=(\sum p_i^2)^{-1}=O(1)\) 与 \(X\sum p_i(Xp_i-1)^2=O(1)\)。另用正峰 DAP10、横首 BU28。物理单位 \(2^j u_0\)。辅助盒 \((t,x,y,z)=(4,4,8,32)\)，前两轴实际步数相同。每批有限布局、正隙、网和相容整步先定，各充分晚外盒各取充分细格，再升物理层取同一保热尾星限。以下缩宽、增行、补满和谱截尾均在上述极限之后。实格镜像翻向键取逆。

写 \(\mathbb S=\mathbb R/4\mathbb Z,\ B_s=e^{-sH},\ Q=\operatorname{Dom}\sqrt H,\ K=\operatorname{Tr}B_4\)，两轴同向识别。沿 [AGC1–3](math_tools/handoffs/2026-12-15/physical-gallerygate275/README.md)，\(R\) 是首部，\(A\) 是 \(R\xi_j\ne0\) 的热理想之和，\(\xi_j\) 为相应非负单位首列。\(R\le A\)，不可互换。采用同一横首参考 \(q_i\)，\(RP\ne0,\ P=P_4^0\)。\(E_I\) 查单行真开段内全部严格内置原读数是否取参考值，\(L_U\) 为闭弧的稠密窗投影，\(J=L_{\mathbb S}\)。\(S_Y(s)\) 是原型限制到型闭域 \(Y\) 的热步，在其二范闭包外置零，\(s=0\) 取闭包投影。\(D_U=Q\cap\operatorname{ran}L_U\)。对任一正长闭弧 \(U\)，含整圈，定义
\[
   {\cal G}_U=\overline{\bigcup_{\pi}
       \left(Q\cap\bigcap_{I\in\pi}\operatorname{ran} E_{\operatorname{int}I}
       \right)}^{\,Q},\qquad
   {\cal C}={\cal G}_{\mathbb S},\quad D=D_{\mathbb S}.               \tag{CLR1}
\]
分割的各段正长、短于一圈。此处在**取型闭包之前**要能选一份有限分割。由 MQR8–9 等同于 [CLP1](math_tools/handoffs/2026-12-15/physical-clearance276/Patch.md) 的共同尺度。

## 2　开核识别

\(D_b\) 在下式中专指 [ALV2](math_tools/handoffs/2026-12-15/physical-alcove269/README.md) 的横开核，与上面的型域以数值下标区分。\(G_b=\sup_\pi\prod_{I\in\pi} D_{|I|}\) 按核序，分割长 \(b\)。则
\[
 \boxed{\quad A\overline{{\cal G}_U}^{\,2}=A\operatorname{ran}L_U,\quad
         A{\cal G}_U\subseteq AD_U,\quad
         A G_b=A S_{\cal C}(b)\quad(b>0). \quad}                    \tag{CLR2}
\]
特别地，限制到活动理想的任意 \(v\in\operatorname{Dom}\sqrt{H^{\rm loc}}\) 满足
\[
       \|\sqrt{H^{\rm loc}}v\|^2=\|\sqrt H v\|^2.                    \tag{CLR3}
\]
这里的 \(H^{\rm loc}\) 为 MQR2 的正时生成元。原先 [MQR4](math_tools/handoffs/2026-12-15/physical-marquetry270/README.md) 只给有号向量的因子二比较。

证明。包含由 AGC2。每个固定分割 \(\pi\) 的乘子积未必有稠密的有限型向量，故不直接拿它们的并作二范闭包。对 \(|U|=h\)，[CLP2、7](math_tools/handoffs/2026-12-15/physical-clearance276/Patch.md) 给
\[
 \operatorname{Tr}_R S_{{\cal G}_U}(b)B_{4-b}
          =\operatorname{Tr}_R S_{{\cal G}_{I_b(0)}}(h)B_{4-h}.       \tag{CLR4}
\]
适用于满圈，见 CLP9 后。令 \(b\downarrow0\)。活动部分上 \(V_b(0)\subseteq{\cal G}_{I_b(0)}\subseteq D_{I_b(0)}\)，两外域随 \(b\downarrow0\) 的并按型范数闭包都给 \(V(0)\)，由 AGC3。右侧趋 \(\operatorname{Tr}_R L_U B_4\)，用 [LNC5](math_tools/handoffs/2026-12-15/physical-lantern271/Capacity.md)。左侧趋 \({\cal G}_U\) 的二范闭包投影配 \(RB_4\) 的迹。该投影为支集投影，因为固定支集交型域的二范闭包为理想。具体地，对其中非负 \(v\) 及 \(0\le w\le v\)，用 \(Q\) 中向量的正部在二范下逼近 \(w\)，再与 \(v\) 取小。先对域中 \(v\) 做，再取二范闭包及递增并。投影与 \(R\) 对易。按 [XTH4 前](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md) 的忠实性即得首式。热步等式用 CLP10–13，证明共同事件的开核相等时保留同一首部正回程。最后用谱定理取回生成元的闭型，给 CLR3。

## 3　可检验的剩余项

[CLH1–8](math_tools/handoffs/2026-12-15/physical-clearance276/Hole.md) 定义 \(\Gamma(s,t)\)。整圈保留每行各有尺度的条件，要求在一只 \(s\times t\) 矩形外另有共同尺度，扣掉处处共同通过的质量。用一次 \(R/K\) 读迹。恰有下列二者之一。

* 对每只正长闭弧 \(A{\cal G}_U=AD_U\)，所有 \(\Gamma=0\)。
* 每只正长闭弧都严格包含 \(A{\cal G}_U\subsetneq AD_U\)。\(\Gamma(s,t)>0\) 对一切 \(0<s,t\le4\) 成立。固定任一 \(s>0\)，有
\[
 \Gamma(s,t)=o(t),\qquad
 \frac{\Gamma(s,t)}{t^2}\longrightarrow\infty,\qquad
 \frac{\Gamma(s,4)-\Gamma(s,4-t)}{t}\longrightarrow\infty
                       \quad (t\downarrow0).                     \tag{CLR5}
\]
  两边一起缩小时对任意固定 \(\epsilon>0\)，
\[
 s^2t^2\max(s,t)^\epsilon=o(\Gamma(s,t)),\qquad
 \Gamma(s,t)=o(st).                                                \tag{CLR6}
\]
所以同一固定宽度、任意趋零高度列上的二次上端即可判第一行。只给出 \(o(t)\) 尚不够。这里的二次是洞长的幂，不是裸格步长的幂。

## 4　没有跨过的条件

本轮排除了两向统一宽度给不同事件、活动细分热步在其型域内另加能量的两条选择。未从原场给 CLR5 所需的二次上端，未证 \(AE_U=AL_U\)、\(AJ=AP\)，也未排空所有近零根。上述路线用真实斜镜和正回程，单靠保正核无法代替，但也没有从中抽出非阿贝尔红外增益。

* 紧致 \(U(1)\) 和三色 Maxwell 仍是动力学检验。自由纵模 \(2\pi/x\) 在方盒 \(x=Y\) 给无量纲 \(2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则为零。这里的四乘四布局未送此纵长极限。
* 未给可排除四维共形窗口的刚度下降或低温费上端。Banks–Zaks 和热边界 \(\mathcal N=4\) 对照不能由开核识别定输赢。
* 有限物理盒若在三维 Ising 解禁闭临界 \(Z=1/T_c\)，本文无跨临界均匀性。未从临界点取单尺度证人，未向冻结的 32 门槛输入未经证明的小量。
