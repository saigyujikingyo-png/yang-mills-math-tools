# SH · 真实 Wilson 的长条翻转、壳增益和中心轨道内的远层消去

**PROVED-DRAFT。** 取 [FR1–3、FR6](../etd62-wilson-stars-20270102/FAR.md) 的时间树、完整周期 Gauss 迹和原点对齐的二进盒。普通各向同性四维 SU(2)，偶时间 h，空间边长 $L=4h$，$m=3L^3$，切口空间键 $x_e,y_e$ 是单位四元数，$Y_e=x_e+y_e$，$z=tY+\sqrt t G$，G 是标准实高斯。写
$$
 S=t\operatorname{Cov}(Y|z),\qquad
 D_A=t\operatorname{Cov}(E[Y_A|z,H_A(r)]|z),\qquad
 R=t\operatorname{Cov}(E[Y|z,W]|z)\preceq S .
$$
A 收纳盒内基点的三个正向空间键。$H_A(r)$ 含到 $A\times\{0,1\}$ 的周期最大坐标距离恰为 r 的各层空间键。W 是远端记录。

* SH1–2 给同一正概率源集上任意多层同时接近 1 的壳增益，甚至有真正的远块键对。**逐源零超限的 FR3 方案失败**。未给远端 W 的响应下界。
* SH3–4 对共同中心轨道内的场，证明在完整目标强度带上，远块协方差与响应配对的总绝对费用趋零。证明只条件化于两端片的共同中心轨道，不需读 W。连续场的轨道均值仍在。
* SH5 在原始 FR6 中剔除一类长串弱源。仍缺其余样本上的加权界。上述三件事各自成立，无须假设对方已经解决。

## SH1 · 同时为多个尺度留下一条可传输的翻转

取 $0<a<b<1$，$a\beta\le t\le b\beta$。固定二次幂 N，$L>32N$，可让 $N=o(\sqrt\beta)$ 增长。用空间单位向量 $u_1,u_2,u_3$，取 $o=(0,N-1,0)$。在空间顶点段
$$
 B=\{o+j u_2:0\le j\le6N\}
$$
上作共同中心翻转，沿全部时间层延伸。令 I 是恰有一个端点在 B 的空间键，$k=|I|=4(6N+1)+2$。作用保持 Wilson 权、树定规以及时间面亏损 $d_l=1-x_l\cdot y_l$，恰翻转 I 上的信号。对固定 $0<\delta\le1/8$ 取
$$
 \mathcal E=\left\{\sum_{l\in I}|z_l|\le\delta\right\}.
$$
给定任意该类 z，两个翻转代表的权比是 $\exp(2\sum_I z_l\cdot Y_l)$，故 I 内每根键均有 $|E[Y_l|z]|\le2\tanh(2\delta)\le4\delta$。源事件的概率严格正，具体下界为
$$
 (2\pi t)^{-2k} e^{-2kt-2\delta-\delta^2/(2t)}
 \left[\tfrac{\pi^2}{2}(\delta/k)^4\right]^k .
$$
这是逐键取半径 $\delta/k$ 的四维球。条件于 $\mathcal E$ 的场律，相对原 Wilson 律按 $\exp(t\sum_I d_l)$ 倾斜后再乘一个因子，归一后该因子在 $[e^{-4\delta},e^{4\delta}]$。由读数密度展开即得。I 外的高斯噪声仍独立于场且保留原律。

用 [GS1](../etd62-wilson-stars-20270102/GAUGE.md) 在原先验的一道反射切口上对任意面集 J 的联合界
$$
 E\exp(s\beta\sum_J d_p)\le(1-s)^{-3|J|/2},\quad 0\le s<1,\quad
 d_p=1-\operatorname{ReTr}(U_p)/2 .
$$
同一个证明可把法向换成任一空间轴，先在未定规的周期场上反射。**不在带源后验上作反射**。设 $J_i$ 分别处在一道反射切口上，切口可不同。取 $p>1$ 使 $pb<1$，$p'=p/(p-1)$，$\lambda=1/(2p')$。由倾斜的分母至少为 1 和 Hölder，
$$
 E[e^{\lambda\beta\sum_{J_i}d_p}\mid\mathcal E]\le
 e^{4\delta}(1-pb)^{-3k/(2p)}2^{3|J_i|/(2p')}.
$$
所以每个 $J_i$ 的亏损和条件期望至多 $C_b(k+|J_i|)/\beta$。这个估计允许与 I 重叠。

## SH2 · 壳上一根键就够了

记 $e=f_0$，$f_j=(o+ju_2,u_1)$。在时间 0 从 e 的两个端点向 $u_2$ 走 j 步，两条路径传输记 P、Q。路上的所有键都在 I 外。把路径各键换成 $\widehat x_l=z_l/|z_l|$ 形成 $\widehat P,\widehat Q$。定义 z 可测的实正交映射 $U_j:w\mapsto\widehat P w\widehat Q^{-1}$。有
$$
 |x_e-Px_{f_j}Q^{-1}|\le\sum_{i<j}\sqrt{2d_{p_i}},\qquad
 |\widehat x_l-x_l|\le |z_l/t-2x_l|.
$$
第一式沿条带逐面作三角不等式，左乘与右乘单位四元数保距。第二式由 $|w/|w|-w|\le |w-x_l|$ 取 $w=z_l/(2t)$。所有条带空间面 $p_i$ 横穿同一 $u_1$ 反射切口。两条轨道和首尾时间面同处时间切口。由 SH1 和
$E[|z_l/t-2x_l|^2|\mathcal E]=2E[d_l|\mathcal E]+4/t$
（只用于 I 外），$|Y_l-2x_l|^2=2d_l$，对 $1\le j\le6N$ 得
$$
 E[|Y_e-U_jY_{f_j}|^2\mid\mathcal E]\le C_{a,b}jN/\beta .
$$
具体地，范数用两个端点误差、j 个面误差乘 2、两路共 $2j$ 个读数误差乘 2 相加，再用 Cauchy 支付 $3j+2$。没有假定面独立。

对所有二次幂 $1\le r\le N$ 同时取 $j=r,6r$。把上式左端先给定 z，再对这些 j 求和，另加 $E[d_e|z]$。所得非负量在 $\mathcal E$ 上的均值是 $O(N^2/\beta)$，因此存在 $\mathcal E'\subset\mathcal E$，概率至少 $\mathbb P(\mathcal E)/2$，该量逐源至多 $\varepsilon=C_{a,b}N^2/\beta$。在 $\mathcal E'$ 上，对于充分小的 $\varepsilon$，
$$
 \operatorname{tr} S_{ee}/t\ge4-16\delta^2-2\varepsilon\ge3 .
$$

取 $A_r=[0,r)\times[N-r,N)\times[0,r)$。$x_{f_r},y_{f_r}$ 都在 $H_{A_r}(r)$。条件均值的平方误差至多为 $U_rY_{f_r}$ 的误差，故同时有
$$
 \boxed{\frac{\operatorname{tr}(D_{A_r})_{ee}}{\operatorname{tr}S_{ee}}\ge 1-\varepsilon/3 .}
$$
于是若要求 $D_{A_r}\preceq q_r(z) S_{A_rA_r}$，哪怕允许逐 z 选比例，在 $\mathcal E'$ 上从固定二次幂 $r_0$ 起的 $Q=\sum d_r q_r$ 至少为 $(1+\log_2(N/r_0))(1-\varepsilon/3)$。这里每层确实有远对。$f_{6r}$ 的盒在第二轴从 $N+5r$ 开始，距 $A_r$ 为 $5r+1>4r$，父对距离至多 $6r$，按 FR2 恰在本层停止。由中心化减小平方差，
$$
 2\operatorname{tr}(S_{e f_{6r}}U_{6r}^{\mathsf T})
 \ge\operatorname{tr} S_{ee}+\operatorname{tr} S_{f_{6r} f_{6r}}-t\varepsilon .
$$
这甚至排除了对每个源都成立的、同层实际远块归一相关随尺度一致衰减的假设。分母取两方差迹的几何平均，相关至少 $1-O(\varepsilon)$。凡局部条件平均保留 $z,Y_{f_r}$ 的可测性，平均后的起点仍能被同一预测器以至多 $t\varepsilon$ 的缩放均方误差逼近，方差迹至多损失 $t\varepsilon$。因此仅在壳内作这类局部轨道平均也无法得到零超限。这里没有把同时成立的源集当成高概率集，也没有排除 [LY](../etd62-wilson-stars-20270102/LAYERS.md) 的增量判据。

## SH3 · 后验双副本中，分歧分量可以独立交换

现在用 $c\beta\le t\le(1+1/h)\beta$，$0<c<1$ 固定。取两端片 $(x,y)$ 在共同顶点中心 $\{\pm1\}^{L^3}$ 下的轨道 $\mathcal O_Z$，**只给端片轨道**。写
$$
 K=t E[\operatorname{Cov}(Y|z,\mathcal O_Z)|z],\qquad
 \Gamma=t\operatorname{Cov}(E[Y|z,\mathcal O_Z]|z),\qquad S=K+\Gamma .
$$
由 [SP1](../etd61-wilson-response-20270102/SPACE.md) 在未乘左端源前的余弧规范不变性，给定两端片时 W 的核在该轨道上恒定。左噪声独立，故给定 $z,\mathcal O_Z$ 后 W 不再改变轨道内分布。全方差给 $R\preceq \Gamma$。具体到 SH1 的事件，对 $l\in I$ 即使再给 W 也有 $|E[Y_l|z,W]|\le4\delta$，因而 $\operatorname{tr}R_{ll}\le16t\delta^2$。可把 $\delta$ 继续减小，SH2 的条件误差常数不变，源事件的概率下界随之缩小。这个结论解释了大壳增益为何不能直接转成 W 的大响应。导数式中的 S 仍须支付 K 的配对费用。

在相同 $z,\mathcal O_Z$ 下独立抽两份端片。各副本与 z 的联合边缘恢复原生成律。轨道内先验均匀，似然正比于 $\exp(\sum z_e\cdot Y_e)$。两副本相对翻转的键集 T 按 x 的符号定义，即使信号碰巧为零也有定义。T 是一个顶点割，在每个空间方格上有偶数条边。空间键以共处一张方格为邻，最大度 12。T 每个连通分量 C 在每张方格上也为偶数。

若 C 在三种基本周期上的模二和全为零，则 C 自身为割。可从根沿任一路径累加 C 的指标，交换相邻坐标步对应方格，绕周期无贡献，故顶点势定义无歧义。若某种周期和为 1，由平行回路之间的方格带，全部 $L^2$ 条平行回路均为奇，故 $|C|\ge L^2$。对本身为割的 C，同时翻转两份副本在 C 上的键，恰好交换两份在 C 上的值，保持 T、条件乘积权及其余键不变。这个操作不需铁磁性。

给定一份真副本与 z，对任意固定割 C，第二份在 C 上全部翻转的概率至多
$$
 \min(1,\exp(-2\sum_C z_l\cdot Y_l^{(1)}))
 \le \exp(-s\sum_C z_l\cdot Y_l^{(1)}),\qquad 0\le s\le 1 .
$$
把第二份沿 C 翻回是一一映射，故可比较总权。选 $s$ 使 $(2s-s^2)t=c\beta$，积分原生成噪声，再用 GS1，得
$$
 \mathbb P(C\subset T)\le p^{|C|},\qquad
 p=(1-c)^{-3/2}e^{-2c\beta} . \tag{SH3}
$$
对**不是割**的固定键集 U，用另一招。若 $U\subset T$，每条键必有一份副本满足 $z_l\cdot Y_l^{(i)}\le0$。枚举两份的分工，对两事件用 Cauchy，再各用同一指数矩，得 $\mathbb P(U\subset T)\le(2\sqrt p)^{|U|}$。两副本共享 z，未作无条件独立假设。

## SH4 · 完整中高强度带上中心轨道内的远层费用趋零

含一条指定键的 n 键连通集不超过 $12^{2(n-1)}$，因可记录有序生成树的深度优先往返步。记 $u=144p,\ w=288\sqrt p$，充分大 $\beta$ 时两者低于 $1/2$。以 e 的 T 分量为出发点，若它是割且不含 f，交换该分量使
$(Y_e^{(1)}-Y_e^{(2)})(Y_f^{(1)}-Y_f^{(2)})^\top$
变号。若 e 无分歧则该项为零。记 D 为 e 与 f 的基点周期最大坐标距离。共面相邻至多移动 1，连通至 f 需至少 $D+1$ 键。用双副本差的二阶矩一半表示条件协方差，先消去分离项，再按 SH3 求和，得到
$$
 E\|K_{ef}\|_F\le 16t\left(u^{D+1}+ w^{L^2}\right).
$$
同一论证还给出条件于中心轨道后、由**两端片的空间外部**额外解释的单键方差界。给出所有距 e 至少 D 的两端片键，记作 B，$M=E[Y_e|z,\mathcal O_Z,B]$。把上述第二因子改为 $M^{(1)}-M^{(2)}$ 后取内积，分量未触及 B 时仍可交换，得到
$$
 t E|M-E[Y_e|z,\mathcal O_Z]|^2\le16t(u^{D+1}+w^{L^2}) .
$$
此式不涵盖 FR 的四维薄壳。若额外给出整圈场的中心轨道，时间方向同一空间位置的壳键可能直接读出符号。

对 FR2 所有终止远对，以 $\|R_{fe}\|_F\le4t$ 和 $\|K_{ef}\|_F\le4t$，按距离 D 的伙伴数 $O((D+1)^2)$ 计得
$$
 E\sum_{\rm far}\left(|\operatorname{Tr} K_{AB} R_{BA}|+\|K_{AB}\|_F^2\right)
 \le C t^2 m\left[(4r_0+2)^2u^{4r_0+2}+m w^{L^2}\right]. \tag{SH4}
$$
若 $\liminf\beta/\log h=b_->0$ 且固定二次幂 $r_0$ 满足 $2cb_-(4r_0+2)>3$，右侧一致为 $o(1)$，按 $dv/v^2$、$t=v\beta$ 积分仍然成立。此处不要求特定调度。近对仍按 FR7 使用完整 S。远对可改用 $\Gamma$ 加上 SH4 误差。**没有**把 $\Gamma$ 当成具有 FR1 空间 Markov 性的矩阵，重用 FR1 需要另证。可直接保留 $\sum_{\rm far}|\operatorname{Tr}\Gamma_{AB}R_{BA}|$ 为剩余费用。这个结论消去了中心轨道内所有长程翻转，尚未消去连续轨道及其均值。

## SH5 · 原 FR6 超限中，一类长串弱读数无需付费

仍用 SH3 强度带。对固定键集 J 和 $0<\theta<1$，在生成律上对 $\exp(-\sum_J|z_l|^2/(2t))$ 作高斯积分，再用 GS1、$t/(2\beta)\le5/8$，得
$$
 \mathbb P\{\sum_J |z_l|^2\le |J|\theta^2t^2\}
 \le [4^{-1}(1-t/(2\beta))^{-3/2}e^{-(1-\theta^2/2)t}]^{|J|}
 \le (C e^{-\gamma\beta})^{|J|},\quad \gamma=c(1-\theta^2/2) .
$$
键邻接现放宽为基点周期最大距离至多 1，度至多 80。记坏盒为存在一组满足上式弱读数条件的连通集，大小至少 r，且有键基点距 A 不超过 r。SH1 的 I 属此类。按每盒 $O(r^3)$ 个起点与 $80^{2(n-1)}$ 种走法，坏盒概率至多 $C' r^3(C'' e^{-\gamma\beta})^r$。令 $E_A=(D_A-q_r S_{AA})_+$，$q_r\ge0$，$D_A^*$ 如 FR6。取迹即得
$\operatorname{Tr} E_A\le\operatorname{Tr} D_A\le 4t\, n_A$，
其中 $n_A\le3r^3$ 为 A 的键数。对 $D_A^*$ 同理。这里只用迹，不声称正部算子单调。由 $\sum_A n_A=m$，
$$
 E\sum_r d_r\sum_A {\bf1}_{\rm 坏盒}\operatorname{Tr} E_A D_A^*
 \le C t^2 m\sum_{r\ge r_0}r^6(C'' e^{-\gamma\beta})^r .
$$
取固定 $\gamma b_-r_0>3$，连同强度积分为 $o(1)$。可把坏盒上余项直接取为 $D_A$。该剔除也适用于 FR4 中 $\|E_A\|_F^2$。因此 SH2 击中逐源假设，却不迫使加权积分发散。剩余问题是在无上述弱串的盒上控制连续场响应，尤其是强读数之间相互抵消的配置。

## 障碍、原文、回攻记录

1. 同一源上的连续尺度是否会同时失收缩。回查 [Montanari–Semerjian 的外部条件化](https://arxiv.org/pdf/cond-mat/0603018#page=4)，SH1–2 反过来用单键构造壳预测器，直接测试真实后验。
2. 弱源条件下曲率偏差可能剧增。回查 [Jaffe–Janssens §IX](https://arxiv.org/pdf/1607.07126#page=41) 和 GS1。SH1 在原律分两个反射方向用矩界，SH2 支付 $O(N^2/\beta)$。
3. 远块中哪些分量可消去。读 [OpenAI 公开稿同条件副本与配对边缘](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/02-replicas.tex#L34-L90)，SH3 采用同轨道同数据的后验副本。没有使用其有限消息信息不等式或无噪投影定理。
4. 同数据使两个副本相关。读 [Aizenman 等 §3、式 (3.5)](https://arxiv.org/pdf/1907.06459#page=7) 的分量交换，SH3 换成键割交换，单独检验周期同调，SH4 控制两端片的真实中心部分。
5. 绕圈与长条会否被体积放大。读 [Chatterjee §6.2](https://arxiv.org/pdf/1811.09770#page=28) 的连通集计数，SH4–5 用本题的高斯积分和联合缺面矩重新给权重。未移用 Ising 的涡旋概率。

共五处回攻。[shell.py](shell.py) 检查条带、周期非割、双副本交换与计数阈值。有限检查不代表已证质量间隙。
