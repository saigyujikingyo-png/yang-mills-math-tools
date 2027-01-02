# TW · 一个双周长圆，逐层测出超额交换自由能

**PROVED-DRAFT。** 普通各向同性四维 SU(2) Wilson 周期格，时圈为 $2L$ 个格步，$L\ge2$。默认时间对径物理距离 $La$ 固定，$a$ 为格距；所有式子先在同一有限空间、同一裸参数计算。正转移 $M_j=M^j$ 保留共同真空、全 Gauss 平均和时间键积分，$Z_j=\mathrm{Tr} M_j$。无须首根归一，禁止有符号扭转。以下核对整张空间片的概率 Haar 取密度。

取 $1\le k\le L$，在两份独立真圆上只保留 0 和 $\pm k$ 三片，在此边缘律交换中央片，所得亲和记 $A_k$。$k=L$ 时两个外片重合，只取一次。再保留从 k 绕至 $2L-k$ 的全部外部路径，给定两外片后它的条件律和交换无关，故亲和相同。所有被删内层连同时间键都须真实积分。$A_1$ 已经积分时间键，与交换裸场不同。

## TW1 · 不除两个小读数

另用**一份时间周长 $4L$ 的普通真圆**，空间尺寸、格距与作用保持相同。取 $v@0,w@2L$，顺、逆时针各有一条从 v 到 w 的长 $2L$ 的弧。第 i 条弧上离 v 和 w 各 k 步的两片记为 $x_i,y_i$，中片为 $u_i$。定义

$$
 D_{i,k}=\log\frac{M_k(v,x_i)M_k(w,y_i)}{M_k(v,y_i)M_k(w,x_i)},
 \qquad D_k=D_{1,k}+D_{2,k},\qquad U_k=\tanh(D_k/2).
$$

$D_L=0$。记 $\mathbb E$ 为这一个 $4L$ 真圆的期望，则

$$
 A_L=\frac{Z_{4L}}{Z_{2L}^2},\qquad
 \boxed{R_k:=\frac{A_k}{A_L}
       =\mathbb E\,\mathrm{sech}(D_k/2)=\mathbb E\sqrt{1-U_k^2}.}
 \tag{TW1}
$$

证明。短圆三片密度为 $M_k(x,v)M_k(v,y)M_{2L-2k}(x,y)/Z_{2L}$。两份作交换，开根相乘，得
$$
 Z_{2L}^2 A_k=\int K_k(v,w)^2\,dv\,dw,\quad
 K_k(v,w)=\iint C(x)M_{2L-2k}(x,y)C(y)\,dxdy,\quad
 C(x)=\sqrt{M_k(v,x)M_k(w,x)} .
$$
当 $k=L$，中间段为恒等，$K_L=M_{2L}$。而在长圆的两条弧上保留 $v,w$ 和从 $x_i$ 到 $y_i$ 的整段空间片，交换 v 和 w。给定端点，弧内的配对权即两份 $M_k(v,x_i)M_k(w,y_i)$ 乘不变的中间载荷。对合后的对数比恰好是 $D_k$（原配除以错配）。长圆交换亲和为 $\int K_k^2/Z_{4L}$。在两配对等权混合下积分偶函数 $\mathrm{sech}(D_k/2)$ 得此亲和，也等于原配下的期望。

**单弧备选。** 给定 $v,w,u_i$，$x_i,y_i$ 分别服从 $v\to u_i$、$w\to u_i$ 两条 L 步独立桥的第 k 片律，两者亲和为
$$
 m_k(v,w,u)=
 \frac{\int M_{L-k}(u,x) C(x)\,dx}
 {\sqrt{M_L(v,u)M_L(w,u)}} .
$$
故 $B_k=\mathbb E\,\mathrm{sech}(D_{1,k}/2)=\mathbb E m_k^2$，这里交换 $x_1,y_1$。两弧中点给定 $v,w$ 同律独立，故 $R_k=\mathbb E[m_k(v,w,u_1)^2 m_k(v,w,u_2)^2]$，从而
$$
 B_k^2\le R_k\le B_k.
$$
随 k 增长，两桥经共同的以 u 为终点的条件转移，故 $m_k$ 非降。始终对真实长圆的 $v,w,u$ 平均。单弧公式不是把两弧当无条件独立。

## TW2 · 逐层的精确能量账

令 $\mathcal F_k$ 为 TW1 中的长圆保留记录，随 k 递减。引入等概率正负标签，正号抽真长圆，负号抽同一长圆但只对换 v 与 w 两片值。保留记录闭合于此对合，所有 k 是同一对全律的投影。因此混合律中 $U_k$ 正好是标签的条件期望，$\mathbb E_{\rm mix}(U_k|\mathcal F_l)=U_l$ 对 $k\le l$ 成立。共同变号下不变的量在混合律和原真圆的期望相同，但不能把逆鞅性质本身换成原律。

任取稀疏剖分 $k=k_0<k_1<\cdots<k_m=L$，由正交分解，
$$
 S_k=\sum_{i=0}^{m-1}\mathbb E(U_{k_i}-U_{k_{i+1}})^2
     =\mathbb E U_k^2,\quad
 \boxed{1-S_k\le R_k\le\sqrt{1-S_k}.}
$$
两端来自 $\sqrt t\ge t$ 和 Jensen。这里的加法没有乘 n 的误差因子。若只想判剩余能否有界，只需端点的一次读数；剖分用于定位最贵的物理距离带。
$$
 -\tfrac12\log(1-S_k)
 \le -\log A_k+\log A_L
 \le -\log(1-S_k).
$$
故固定物理厚度 $k(a)a\to s>0$ 时，**超额**代价一致有界等价于 $\limsup S_{k(a)}<1$。**总**代价还须有 $A_L$ 的一致正下界。若 $S$ 迫近 1，则超额也发散。此处只判断有界性，未自动给出极限。

**正的精细增量。** 令 $c_j=\binom{2j}{j}/[4^j(2j-1)]$，$j\ge1$。对 $k<l$，
$$
 R_l-R_k=\sum_{j\ge1}c_j\,\mathbb E\!\left[
 U_k^{2j}-U_l^{2j}-2j U_l^{2j-1}(U_k-U_l)\right].
$$
展开 $1-\sqrt{1-x}$，使用逆鞅消去线性项，再用偶对称换回原律。括号逐样本非负。截至 J 项，**所有层合计**剩余至多 $\binom{2J}J/4^J$，因为每个偶矩差按整条剖分望远镜相消、系数尾和由相邻中心二项式之差给出。
**从有界走向稳定。** 第一项给下端；由 $|\sqrt{1-u^2}-\sqrt{1-v^2}|\le\sqrt{2|u-v|}$ 和两次 Cauchy 得
$$
 \tfrac12(S_k-S_l)\le R_l-R_k\le \sqrt2\,(S_k-S_l)^{1/4}.
$$
若 $A_L$ 趋于正数，固定闭物理厚度区间内最薄处 $S\le1-\delta$，且在一个含两端的稠密网格上 $R$ 逐点收敛，另有网格剖分使**先加细再细分**的最大单格 $S_k-S_l$ 上极限可任意小，则 $-\log A_k$ 在此区间上一致收敛到连续函数。证明为先用上式把格内变化压小，取有限网格端点的共同 Cauchy 指标，再用对数在正下端以上 Lipschitz。也可给定纵向反复逼近的同一套有限偶矩读数，用上面的显式尾界在各网格端验证 R 收敛。只测一个二次矩通常不足以识别极限值。

## TW3 · 不知道有效核时，用同一批路径作双向认证

以 TW1 的一份真实 $4L$ 圆为起点。固定 r 为 $\mathcal F_k$，只交换其中 v、w。用 ETD47 PA1 的路径构造，在未保留键上逐步从原配转至错配，含反向配对的日程。记原路径与对换 r 后反向路径律为 $\Gamma,\tilde\Gamma$，工作量 $W=\log(d\tilde\Gamma/d\Gamma)$。置
$$
 H=-\tanh(W/2),\qquad
 g=g(r),\quad g(Jr)=-g(r),\quad |g|\le b<1 .
$$
g 可以是任何局部提案，但必须只读最终保留记录，且不能用本批验证样本训练再直接报置信区间。正反路径投影到 r 的律正是上述两标签的边缘，故混合路径律下 $\mathbb E(H\mid r)=U_k$。$H,g$ 同时变号，下面的均值都可仅从原正向路径取得。
$$
 \boxed{\mathbb E_\Gamma\sqrt{1-H^2}
 \le R_k\le
 \mathbb E_\Gamma\frac{1-gH}{\sqrt{1-g^2}}},\qquad
 \boxed{\mathbb E_\Gamma(2gH-g^2)\le S_k\le\mathbb E_\Gamma H^2.}
$$
第一式对 $x\mapsto\sqrt{1-x^2}$ 用条件 Jensen 与 g 点切线；第二式用条件平方与平方配方。左右读数的差逐样本非负；第二式的夹宽正是 $\mathbb E_\Gamma(H-g)^2$。第一式上读数至多 $\sqrt{(1+b)/(1-b)}$，故裁剪强度须计入采样误差。任意超出 $[0,1]$ 的界在**取均值后**再裁剪。原始路径效率不足时，仍可用上界检验失败。不能把各 k 分别扩大的路径后验 H 当作同一逆鞅，直接作平方差；相邻层的差采用上下界交叉相减。单圆 v、w 两端均参与作用；不能直接调用默认双副本只换一个时间片的更新代码。

**参考与复验。** TW1 对照 [Léonard 的桥分解 (1.1)](https://arxiv.org/pdf/1308.0215#page=2)、[Cullina 等定义 1](https://arxiv.org/pdf/1805.03829#page=2)，将平方根循环改嵌到普通双周长圆。TW2 的二元标签与凸增量参照 [Reid–Williamson 定理 7 与第 4.5 节](https://www.jmlr.org/papers/volume12/reid11a/reid11a.pdf)，信息单调方向核查 [van Erven–Harremoës 定理 9](https://arxiv.org/pdf/1206.2459#page=8)。TW3 借 [Nguyen–Wainwright–Jordan 第 2.1 节](https://arxiv.org/pdf/0809.0853#page=3) 的变分对偶和 [Crooks 路径反演](https://arxiv.org/pdf/cond-mat/9901352#page=3)。[tower.py](tower.py) 在非平凡正有限转移上核验三片交换、双周长读数、稀疏能量和双向界。有限格数学待外审；真实弱耦合极限的预算、界宽与连续性假设仍 **OPEN**。

**现场接口。** [tower_path.py](tower_path.py) 的 `observe(shape,beta,read,k,levels,sweeps,seed,trial_scale=0.01)` 接受一份平衡 Wilson 场。`shape=(4*L,Nx,Ny,Nz)`，各空间周期至少 4，`read((t,x,y,z),mu)` 固定返回同一场的正向键四元数，实部在首，时间方向 0。两中央片均固定，只更新四臂的所有时间键与严格内部空间键，共 $4[k+3(k-1)]N_x N_y N_z$ 个。保留外弧时间键不影响 TW1，因给定相邻空间片后其条件律在交换下不变。对数权在线性插值的各内点做正反等概率顺序的整轮 Haar 提案 Metropolis，故每轮自伴，日程与反向交换配对。用六片空间方格构造奇函数 g。输出 R、S 各两个读数，在理想算术与正确输入律下取期望后给出下界、上界；$k=L$ 直接返回恒等值。脚本自测用合成键核验全作用、交换符号、更新范围和局部改变量，不提供平衡样本或连续极限数据。
