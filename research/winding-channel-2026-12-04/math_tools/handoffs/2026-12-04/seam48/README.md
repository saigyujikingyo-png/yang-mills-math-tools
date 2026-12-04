# 原四维 Wilson 换轴缝的规范轨道与相邻裸耦合

在与[第 47 轮](../mass47/README.md)相同的基本表示 \(SU(2)\) 等边格上，记 \(N=P/a\ge5,\ V=N^4\)。普通闭合记 \(0\)，末片交换空间轴 1 和 2 的闭合记 \(R\)。两个几何都采用归一 Haar 和
\[
 S_b=\sum_f(1-P_f^b),\quad P_f^b=\tfrac12\operatorname{ReTr}U_f^b,\qquad
 Z_b(v)=\int e^{-vS_b}\,dU,\quad q_b=\log Z_b,\quad D=q_0-q_R .
\]

**在原固定周期的完整去截止极限中，若直接沿用同一组有向边变量，两种时间闭合的完整概率律总变差趋于一。** 在这个具体的换缝重权中，设 \(w=d\mu_R/d\mu_0\)。沿原裸耦合，所有充分细格满足
\[
  \log {\mathbb E}_0 w^2\ \ge\ v(3N^3-N^2)-90N^3.                    \tag{1}
\]
两几何的配分比仍可接近一。另有实际有符号面能上界
\[
 |D'(v)|\ \le\ \frac{80N^4+(9N^3+3)\log v}{v}\qquad(v\ge1).         \tag{2}
\]
第 47 轮首次接触要求 \(D'<kL/\sinh L\)，式 (2) 还付不起这个精度。下面分别算出式 (1)、反向重权的代价，以及在同一几何分段改变裸耦合所需的区间数。原模型与外部稳定性定理的几何在各处注明。[原 Wilson 面权](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L29)

## 单片作用的统一估计

取 \(r=3V+1,\ r'=3(N-1)N^3\)。两几何均有 \(V\) 个顶点、\(4V\) 条边和 \(6V\) 张面。对任一根树作规范固定，利用左右 Haar 不变性，树上 \(V-1\) 条边可取单位，其余 \(r\) 条边仍以乘积 Haar 积分。令 \(\theta\in[0,\pi]\) 为单位四元数到单位元的角距离，Haar 径向密度为 \(2\sin^2\theta/\pi\)。当 \(0<s\le1\)，球质量至少 \(8s^3/(3\pi^3)>s^3/12\)。把树外全部边限制在 \(s=1/(4\sqrt v)\) 内，每个面有 \(v(1-P_f)\le v(4s)^2/2=1/2\)。因此
\[
     Z_b(v)\ge e^{-3V}(768^{-1}v^{-3/2})^r .
\]
求上界时只保留 \(N-1\) 个不穿时间缝的相邻时间层之间的跨时面，把这些层之间的竖直边以森林规范固定。每条空间边在时间方向组成一条开放链，从末片逐层用 Haar 积掉，给出 \(Z_b(u)\le z(u)^{r'}\)，其中
\[
 z(u)=\frac{2}{\pi}\int_0^\pi \sin^2\theta\,e^{-u(1-\cos\theta)}d\theta,\quad
 z(v/2)\le\frac{\pi^{5/2}}{2v^{3/2}}<9v^{-3/2},\qquad z(u)<4u^{-3/2}.
\]
这里用 \(1-\cos\theta\ge2\theta^2/\pi^2,\ \sin^2\theta\le\theta^2\)。由 \(q_b\) 凸性，
\[
 v{\mathbb E}_b S_b\le 2[q_b(v/2)-q_b(v)]\le 80V+(9N^3+3)\log v .    \tag{3}
\]
两种非负作用均满足 (3)，且 \(D'={\mathbb E}_R S_R-{\mathbb E}_0 S_0\)，给出 (2)。当 \(v\ge1,\ \log v\le N\) 时，(3) 至多为 \(90V\)。原 \(v=\beta(P,a)\sim b\log(1/a)\) 在每个固定 \(P\) 都最终满足这一条件。Faria da Veiga 与 O'Carroll 在自由边界和普通周期格上证明了规范固定后的分离配分界。这里保留 \(r-r'=3N^3+1\) 的边界项，并在换轴格重新作这两个 Haar 积分。[原文 v2，定理 1 的证明](https://arxiv.org/pdf/2205.07376v2#page=33) · [原耦合量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L9-L20)

换轴映射环面的时间平移在越缝时同时重标空间。它保持 Haar 和作用，并把所有跨时面的一张层映到下一层。因此两几何各自在某一时间层的期望跨时作用和至多 \({\mathbb E}_b S_b/N\)。这一步没有假设换轴格在三个空间坐标上逐点平移不变。

## 不匹配方环的精确 Haar 律

同一数组中，最后一片的空间边 \(B_i(x)\)、顶片边 \(E_i(x)\) 和最后一步竖直边 \(T_x\) 分别按起点、方向编号。对 \(\sigma=I,R\)，跨缝面的有向乘积取
\[
 B_i(x)T_{x+e_i}E_{\sigma i}(\sigma x)^{-1}T_x^{-1}.
\]
在 \(\sigma\) 的几何中，竖直边的终点是顶片 \(\sigma x\)。把另一个几何的方环拿来读时，顶片上出现两条边的端点集 \(\{x,x+e_i\}\) 与 \(\{Rx,R(x+e_i)\}\)。只有 \(i=3,\ x_1=x_2\) 的 \(N^2\) 条边相同。其余 \(M=3N^3-N^2\) 条边里，至少一个顶点在顶片端点中恰出现一次。独立用 Haar 变量在该顶点作局部规范变换，相应矩阵乘积中出现一次左乘或右乘的 Haar 因子。故每个不匹配方环在另一几何下的整个群值为 Haar，其半迹均值为零。局部规范不变性在任何裸耦合都成立。

交换的这两套面之外，完整数组上的两个作用逐项相等。置 \(B_b=\sum_{\rm mismatch}{\mathbb E}_b(1-P_f^b)\)。令 \({\rm KL}(b\|c)=\int\log(d\mu_b/d\mu_c)\,d\mu_b\)，便有精确公式
\[
 {\rm KL}(R\|0)=v(M-B_R)+D,\qquad
 {\rm KL}(0\|R)=v(M-B_0)-D .                                          \tag{4}
\]
例如第一式所用的 \({\mathbb E}_R(S_0-S_R)\) 恰等于 \(M-B_R\)。正转移与换轴对合给 \(0<Z_R=\operatorname{Tr}RT^N\le\operatorname{Tr}T^N=Z_0\)，故 \(D\ge0\)。又 \(B_b\le{\mathbb E}_b S_b/N\)。在 \(\log v\le N,\ v\ge1\) 的实际区间，两个 KL 的和在 \(2vM-180N^3\) 和 \(2vM\) 之间。Jensen 给 \(\log{\mathbb E}_0 w^2=\log{\mathbb E}_R w\ge {\rm KL}(R\|0)\)，即得 (1)。普通几何下未归一的直接换缝权 \(e^{-v(S_R-S_0)}\) 的相对方差恰为 \({\mathbb E}_0w^2-1\)。[正 Wilson 转移](https://doi.org/10.1007/BF01614090)

两个方向都有一项独立的区分检验。只取 \(i=3,\ 0\le x_1<x_2<N,\ x_3=2j,\ 0\le j<\lfloor N/2\rfloor\)。其
\[
               K=\binom N2\lfloor N/2\rfloor\ \ge\ 4N^3/25
\]
组顶片端点两两不交。在错误几何的律中，分别在每组的一次顶点上作独立 Haar 规范变换。给定原配置，所得 \(K\) 个群值的条件联合分布恰为乘积 Haar。对相应正确面定义事件 \(A_b=\{K^{-1}\sum(1-P_f^b)\le v^{-1/2}\}\)。由 (3)、时间平移和 Markov，
\[
 \mu_b(A_b)\ge1-\frac{563}{\sqrt v},\qquad
 \mu_c(A_b)\le[e\,z(\sqrt v)]^K
       \le[\,4e\,v^{-3/4}\,]^K \quad(c\ne b,\ \log v\le N).            \tag{5}
\]
第二式是每个独立 Haar 半迹的 Laplace 变换，错误几何的裸耦合甚至可以另取任意值。原固定 \(P\)、\(a\to0\) 有 \(v,N\to\infty\)，故 \(\|\mu_0-\mu_R\|_{\rm TV}\to1\)。任一方向的归一权还有 \({\mathbb E}_c(d\mu_b/d\mu_c)^2\ge\mu_b(A_b)^2/\mu_c(A_b)\)。这个结论依赖具体的同边数组识别。

可将挡住直接重权的这组规范变量先精确积掉。给定最后一层竖直边 \(T_x\) 以外的全部边，定义正积分
\[
 {\cal K}_{\sigma,v}(B,E)=\int\prod_x dg_x\
  \exp\!\left(v\sum_{x,i}\tfrac12\operatorname{ReTr}
       [B_i(x)g_{x+e_i}E_{\sigma i}(\sigma x)^{-1}g_x^{-1}]\right).
\]
令 \(\mathcal F\) 为余边生成的 \(\sigma\)-代数，则
\[
 {\mathbb E}_0[e^{-v(S_R-S_0)}\mid\mathcal F]
                         ={\cal K}_{R,v}/{\cal K}_{I,v}.
\]
两边取期望均给 \(Z_R/Z_0\)，新读数的方差恰减少原读数关于 \(\mathcal F\) 的平均条件方差。积分后的两端在余边上有同一套顶点规范变换，式 (5) 的测试包含已积掉的 \(T_x\)。这些恒等式提供一个具体的缝积分；其剩余方差与 \(D'\) 的有符号消减仍待控制。

## 同一几何中相邻耦合的体积代价

两个原几何在所有 \(v\ge128\) 另满足
\[
       q_b''(v)=\operatorname{Var}_{b,v}(S_b)
                    \ \ge\ \frac{V}{3648v^2}.                          \tag{6}
\]
固定单边 \(e\) 以外的边后，与它相邻的六个半迹之和为单位四元数 \(U_e\) 同六个单位四元数之和的标量积。令这组六项之和的长度为 \(t_e\le6\)；作一次旋转，条件作用随机部分为 \(-t_e X\)，其中 \(X=\cos\theta\) 的条件密度相对 Haar 正比于 \(e^{vt_e X}\)。逐配置有
\[
      6-t_e\le\sum_{f\ni e}(1-P_f),\qquad
      {\mathbb E}\#\{e:t_e\ge3\}\ge4V-\tfrac43{\mathbb E}S_b\ge8V/3 .
\]
末步对 \(N\ge5,\ v\ge128\) 使用 (3) 及 \((80+2\log v)/v\le1\)。

记 \(z=vt_e\ge4\)，\(Y=z(1-X)\) 的密度正比于 \(e^{-y}\sqrt{y(2-y/z)}\)（\(0\le y\le2z\)）。归一分母至多 \(\sqrt{\pi/2}<2\)。区间 \([1/2,1]\) 和 \([2,3]\) 各自的概率至少 \(1/16,1/32\)。由两份独立 \(Y,Y'\) 的差平方得到 \(\operatorname{Var}Y\ge1/512\)。将共面的边连邻接边，此图最大度数至多 \(6\cdot3=18\)，可分 19 色。在一个颜色内给定其余边，所选边独立，各自对总作用条件方差贡献 \(t_e^2\operatorname{Var}X\)，在 \(t_e\ge3\) 时至少 \(1/(512v^2)\)。分别应用全方差公式，再对 19 色相加即得 (6)。

同一 \(b\)、同一 \(N\) 的两种裸耦合 \(v,u\ge128\) 的 Hellinger 亲和度为
\[
 A_b(v,u)=\frac{Z_b((u+v)/2)}{\sqrt{Z_b(u)Z_b(v)}}
 \le\left[\cosh\!\left(\tfrac12\log(u/v)\right)\right]^{-V/3648}.      \tag{7}
\]
等式直接积分平方根密度。上界由 \(q_b(v)+(V/3648)\log v\) 的凸性得到。因此若要求每段的亲和度至少为固定 \(\eta\in(0,1)\)，每段 \(|\log(u/v)|\) 至多 \(2\operatorname{arcosh}(\eta^{-3648/V})=O_\eta(N^{-2})\)。

这一段数标度也有同阶上界。令 \(\psi_b(v)=\sqrt{d\mu_{b,v}/dU}\)，则 \(\|\partial_v\psi_b\|_2=\sqrt{q_b''(v)}/2\)。任何 \([s,t]\subset[s,2s]\) 上，Cauchy 与 \(q_b'(t)-q_b'(s)\le{\mathbb E}_{b,s}S_b\) 给曲线长度至多 \(\sqrt{s{\mathbb E}_{b,s}S_b}/2\)。若 \(128\le s\le B,\ \log B\le N\)，由 (3) 此数至多 \(\sqrt{90V}/2\)。分倍增区间相加，给两几何用同一划分时可按两条曲线的总长度均分。每段的长度若 \(\le\sqrt{2(1-\eta)}\)，则各自端点亲和度 \(\ge\eta\)。于是对 \(B\ge256,\ \log B\le N\)，在 \([128,B]\) 同时保持两套原几何规定重叠的最少区间数为
\[
                      \Theta_\eta\!\big(N^2\log(B/128)\big).            \tag{8}
\]
从固定 \(v_0>0\) 到 128 的长度另至多 \(\frac12\sqrt{128\cdot12V}\)（逐几何）。故在实际 \(B=\beta(P,a)\) 上 (8) 给数量级 \(N^2\log\log(1/a)\)。上界是按精确原律取点的存在性结论。Hellinger 亲和本身不控制单边重要性权的二阶矩。

在每个固定 \(P\)，令 \(j\) 为原网格索引，\(N_j=P/a_j\ge j\)（从正整数分母的严格递增可得），\(v_j=\beta(P,a_j)\to\infty\)。有无穷多正向步满足 \(\log(v_{j+1}/v_j)\ge j^{-3/2}\)，否则所有正步的尾和有限。把这两个实际耦合放在同一张 \(N_j\) 格或同一张 \(N_{j+1}\) 格上比较，(7) 迫使沿这些步 \(A_b\to0\)，因为 \(\log\cosh(j^{-3/2}/2)\ge c j^{-3}\)，而 \(N_j^4\ge j^4\)。这里比较的是同一格上使用邻级耦合的完整 Wilson 律。跨格的重整化推前要另给变换。在 \(v\ge128\) 各用 \(m\) 个独立配置且两套样本相互独立时，原始面和样本均值之差的方差至少 \(2V/(3648\,m v^2)\)。两几何配对与条件积分仍可利用额外的信息。

## 从热端到指定相的量词核查

一个换轴的固定动量平面已经足以得到所需平移。写 \(\rho=T^N/Z_0,\ r=Z_R/Z_0\)，\(M_0=\{p:p_1=p_2\bmod N\}\)。换轴把其余每个动量纤维搬入正交纤维，其在固定纤维上的实迹至多为该纤维的热权，故 \(\Pr_\rho(M_0)\ge r\)。取 \(w=k(e_1-e_2)\)；\(U_w\) 在 \(M_0\) 上恒等，在其余纤维的相位实部至少 \(-1\)。实正的平移缝比 \(r_w=\operatorname{Tr}\rho U_w\) 满足
\[
 r_w\ge 2r-1,\qquad
 1-r_w^2\le 1-(2r-1)_+^2\le 4(1-r)
     =\frac{8e^{-G_N}}{1+e^{-G_N}} .                                  \tag{9}
\]
这将第 47 轮用于热端传递的常数从 16 降至 8，全立方群的六个共轭换轴仍可用于其更强的“两格角”动量结论。对照取 \((\mathbb Z/2)^3\) 的平移规则表示，在动量零的热权取 \(9/16\)，其余各取 \(1/16\)。对应的单步转移可取 \(T=I+(9^{1/N}-1)\mathbf1\mathbf1^*/8\)，位置核逐项为正。此时 \(r=3/4,\ r_w=1/2\)（\(k\) 奇），(9) 的首个方差上界取等。

取原选定的周期列，记 \(L=\limsup_P\limsup_{a\to0}G_N(\beta(P,a))/P\)。对每个 \(0<g<L\) 先取固定 \(g<M<L\) 及整数 \(q\) 使 \(g<M(1-1/q)\)，再沿无界子列选逐周期任意细的格使 \(G_N>MP\)。取同一固定非零物理位移 \(ak\to d\)。对每个正时间词 \(C\)，热跃迁窗上的上界为 \(C_{q,C,g}(1+e^{Pg})[8e^{-G_N}]^{1-1/q}\)，随这条提取而趋零。高矩用每个词自己的有限 \(q\)、固定正分离和所有分级标签。强度在此无须对无穷多个词同时一致。[热端换端式 (4)–(6)](../../../../scalar/local_thermal_curvature.md) · [实际分离高矩量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L45-L49)

完整网格行由公开的分离涂抹测试收敛给出。若用点词，其额外的固定周期位置收敛在接受接口的 positions_uv 中明确登记。也可统一取在小正时间盒里各槽支撑严格分开的乘积涂抹词，先传固定测试及其固定时间平移，再用该族在各相的稠密性。要同时识别拉普拉斯变换的一组参考时距，依次给可数稠密时距及每个已选词的前若干行取够细的格；热窗条件在每个选定周期有任意细格可用。用参考时距两侧的正间隔配对建立有限格双边阻尼谱的紧性，再以双边 Laplace 变换唯一性识别相混合的正能测度。此步骤需要 \((0,g)\) 内连续非负测试的零积分。逐相反射词的连续性、统一有界的固定词范数和多项式逼近，再由满支撑将零积分传到指定相。有限格上一个小的正热权不能单凭满支撑给指定相数值界。[固定周期与体积极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L74-L81) · [附加位置极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L24-L36) · [实际见证中的位置、相平均与满支撑](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L41-L61)

沿 \(w\) 的平移差在正能空间上稠密。对平行分量固定为 \(c=2\pi k/|w|\) 的谱向量，沿该方向作任意非零快度 \(\lambda\) 的 boost，原平面与变换后的平面交集要求 \(E=\pm c\tanh(\lambda/2)\)，这与前锥 \(E\ge|c|,\ E>0\) 冲突。强连续性排除了任一这类谱向量，可数并后得到正能空间中的结论。用全部已登记的正时间局部词，给每相 \(\Delta_\xi\ge L\)。剪切应力单独转到全谱时使用固定相的局域 Ward 荷。其生成与乘积法则作用在共同域上的全部紧支撑有限复词及其和，空间切断须覆盖该词及整个时间测试带的因果邻域。若改用一个较小的测试族，还需证明其复线性张成在该相稠密。[每相的前锥与唯一真空](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L47-L75) · [逐相正时间盒的稠密族](../../../../scalar/local_word_density.md) · [Ward 对有限词的 Leibniz 规则](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L48-L68) · [荷的时间测试与空间截断](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L12-L49)

最后对 \(g<L\) 取并，排除的是开窗 \((0,L)\)。这已给 \(\Delta_\xi\ge L\)，可保留阈值处的谱。第 46 轮同一剪切在候选质量正好 \(L>0\) 时的整线积分成立，还使用其四维质量壳密度的端点衰减。取只有阈值原子的正核 \(W(t)=e^{-Lt}\) 作反向核查，则 \(\int_s^\infty e^{L(t-s)}W(t)\,dt=\infty\)。把热端开窗直接用于一般正核的临界积分会在这一步出错。式 (1)–(9) 均未给出 \(L>0\) 或第 47 轮的加权响应 \(x<\infty\)。[剪切积分的质量端点](../shell46/README.md)

## 复算

从项目根运行以下命令。仅需 Python 标准库，不写文件。

~~~sh
python3 -B math_tools/handoffs/2026-12-04/seam48/check.py
~~~

程序分别建立普通和换轴格的定向链映射，逐面核对闭合、错缝的一次顶点、所选独立组和跨时层平移，在非对易 \(SU(2)\) 配置上作精确有理规范积分，并以有理数核验 (2)、(5)、(6) 的常数。计算只复核这些有限步骤；原弱轨迹上正质量余量仍取决于有符号扇区响应。[复算源文件](check.py)
