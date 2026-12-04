# 两个局域面读者与原时间波的有符号矩阵

普通周期空间 \(L^3\) 的各向同性 \(SU(2)\) Wilson 作用，裸耦合 \(\beta=2.299188\)。在同一盒先取时间真空，\(P\) 归一为正自伴收缩。选循环法向 \(n\)，另两轴按 \(a,b\) 排列。令 \(p,q\) 是同起点的 \(an,bn\) 基本面半迹，
\[
 G_k=L^{-1}\sum_{x_\perp}(p-q)(x_\perp,k),\quad
 J_k=L^{-1}\sum_{x_\perp}(p^2-q^2)(x_\perp,k),\qquad M=L^{-1/2}\sum_k G_k .
\]
\(J\) 的每个分量只含一个局域面的平方。给中央旧有向面 \(k\) 后，新读者 \(X=(G_{k+1},J_{k+1})\) 用到第 \(k+1,k+2\) 层。\(O_k\) 是旧面内两种切向 \(2\times1\) 矩形之差，求和除以 \(L\)。所有测量保留同一偏振，统计单位是整条外链。

## 同一时间表与平移

令 \(p_1(x)=x,\ p_2(x)=x/256-11x^2/64+x^3\)，列向量组成 \(F_i=p_i(P)M,\ B_i=p_i(P)G_{k+1}\)。沿法向平均的正交投影记为 \(\mathcal P\)。由 \(P\) 与平移交换，
\[
 \mathcal P B=L^{-1/2} F=\alpha F,\qquad F^*B=\alpha F^*F.
\]
程序从两个原面各自的半迹及平方出发，逐臂独立执行相同滤子。\(B_i\) 的传播可能读取整个中央片。带内可实现试词取 \(Y=(X-O_k\gamma)D\)，\(\gamma,D\) 在独立外链上冻结。原词表亦以 \(D=I\) 单列。训练时第二源乘 32，输出时恢复 \(f_\star\) 原单位。[原同源恒等式](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/946190d622748abfec4055559618339f0e83fca9/research/winding-channel-2026-12-04/math_tools/handoffs/2026-12-04/winding-channel/LOCAL.md)

记 \(\Pi=\Pi_{A_0,E}\) 为旧面和真实远时间端片的条件投影，添新带后的投影为 \(\Pi_1\)，\(\Delta=\Pi_1-\Pi\)。对已实测带内词 \(\Delta Y=Y-\Pi Y\)。定义
\[
 A=F^*F,\quad C=F^*Y,\quad G=Y^*Y,\quad G_0=(\mathcal PY)^*\mathcal PY,\quad
 R=F^*\Delta Y,\quad K=Y^*\Delta Y .
\]
\(R\) 的行是两个源，列是两个读者，两处非对角元分别估计。\(K\) 是单布局的完整成本。先在每个切口形成平移平均后乘积，得到 \(G_0=L^{-1}\sum_{h=0}^{L-1}E_k[Y_k^*Y_{k+h}]\)，每个相对位置的交乘均已留档。矩阵 \(2\alpha\,\mathrm{sym}(C)-G_0\) 的链读数直接消掉源平方，等于 \(\alpha^2A-(\alpha F-\mathcal P Y)^*(\alpha F-\mathcal P Y)\)。

## 两种独立分支的用途

在原 288 层热圆，每帧用八个相隔 36 格的切口。每个切口的前、后六格臂分别钉住完整空间端片。各臂从真实父场起步运行两路独立随机数。逐个单面读取一根切向边的条件均值；若 \(h\) 为完整六钉，\(u\) 为组成该面的单位四元数，\(p=U\cdot u,\ r=\beta|h|,\ s=\hat h\cdot u,\ a=I_2(r)/I_1(r)\)，则
\[
 E[p\mid h,u]=a s,\qquad E[p^2\mid h,u]=a/r+(1-4a/r)s^2 .
\]
\(r=0\) 时二阶矩为 \(1/4\)。条件分布在钉轴的三个垂直方向各向同性。独立一维 Haar 积分检查了 40 组强度与角度。正负两侧先在各自的 1、2、3 步上合成，再跨臂、跨随机流配对。原作用给定这些时间片后在开臂上因子化，各次扫保持条件律。三种时距共享同一侧内流，左右两臂的交乘保留所有有符号交叉。[Lüscher–Weisz 的原时间切片方法](https://arxiv.org/abs/hep-lat/0108014)

第二种分支保留旧面与整个时间区间 \([-6,6]\) 的外部。由一个平衡父场启动两份独立热浴，每支在第 \(4,8,\ldots,32\) 次扫读取同一个四维向量。前两分量是正负两时间准备的平均 \(\widetilde F\)，后两分量是中央带内读者 \(Y\)。若 \(T\) 为这八次读取的平均条件算子，同根两支的对称交乘给 \(U=\mathrm{Gram}(T(\widetilde F,Y))\)。对于仅给中央旧面 \(A_0\) 的投影，\(\Pi_{A_0}\widetilde F=\Pi_{A_0}F\)，且 \(\Pi_{A_0}T=\Pi_{A_0}\)。因此以 \(V=(F,Y)\)，
\[
 S=\frac{V^*O\,O^*V}{\|O\|^2}
 \preceq B_0=V^*\Pi_{A_0}V\preceq U .
\]
\(B_0-S\) 是同一正块 \(U-S\) 的压缩上界范围内的矩阵。对每对指标，用 \(0\preceq B_0-S\preceq U-S\) 的二坐标收缩，得到
\[
 \left|(B_0)_{ij}-(U_{ij}+S_{ij})/2\right|
       \le \sqrt{(U_{ii}-S_{ii})(U_{jj}-S_{jj})}/2 .
\]
这是在正块平方根两侧使用 \(\|T_0-I/2\|\le1/2\)，其中 \(0\le T_0\le I\)。可在正块的支撑上工作。程序再与源及读者自身平方给出的 Cauchy 区间相交，保留有符号的 \(U_{ij}\)。单条有限分支拟合不足时，\(U\) 的超额应保留在区间内。[同根有符号旧面比较](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a763a63fc6332116611451ce44c1b58cae43ec63/research/oriented-wilson-2026-12-04/math_tools/handoffs/2026-12-04/oriented-wilson/SIGNED.md)

对仅依赖中央片的 \(v\)，两端的后验界为 \(\|(\Pi_{A_0,E}-\Pi_{A_0})v\|^2\le16\|v\|_\infty^2 S_{2\ell}\)，其中 \(S_j=\operatorname{Tr}P^j-1\)。完整联合矩阵报告取 \(\ell\ge96\)。中央读者的 \(U_{YY}\) 还直接支配给定 \(A_0,E\) 的 Gram，因为旧面有限扫固定 \(\ell\ge6\) 的每对真实端片。对含时间插入的 \(\widetilde F\)，先回到中央旧面，再为远端片付费。在同一联合事件内，以 \(R=C-(V^*\Pi V)_{FY}\)、\(K=G-(V^*\Pi V)_{YY}\) 得逐元有符号包围。量 \(\|\Delta Fc\|^2\) 至少为 \(|c^*Rt|^2/(t^*Kt)\) 对所有可用 \(t\) 的上确界，分母另用 \(c^*Ac\)。

## 用实际源分母筛尺度

对第二个冻结读者 \(g\)，记 \(g_0=\|\mathcal P g\|^2\)，\(v\) 为 \(U_{gg}\) 上端。平移同时移动旧面，故
\[
 \|\mathcal P\Delta g\| \ge [\sqrt{g_0}-\sqrt v]_+ .
\]
若某实数 \(\lambda\) 使 \(\|\alpha f_\star-\lambda\mathcal P\Delta g\|<\alpha\|f_\star\|\)，由三角不等式必有
\[
 |\lambda|^2[\sqrt{g_0}-\sqrt v]_+^2 < 4\|f_\star\|^2/L.
\]
本式只支付旧预测的上端和零法向动量的强度，任意容易测量的高动量误差都未进入该筛选。六格原尺度在合并同盒旧分母的工作事件上被排除。重新缩放是线性逼近系数的变化；平方投影份额对非零缩放不变。要建立正份额，仍要使实际有符号净配对远离零。

第一源可另用 \(\langle PM,G_{k+1}\rangle=W_1/\sqrt L,\ \|PM\|^2=W_2\)。对 \(Y_1=G_{k+1}-\gamma_1 O\)，
\[
 \langle PM,\Delta Y_1\rangle
 \ge W_1/\sqrt L-\gamma_1\langle PM,O\rangle-\sqrt{W_2 U_{Y_1Y_1}} .
\]
用实测完整单布局 \(G_{11}\) 给第一份额。在每个同盒时间真空，原法向反射正性还给分离层的同面配对非负，从而 \(\|G_{k+1}\|^2\le W_0=\|M\|^2\)。由于 \(\Delta G_{k+1}=\Delta Y_1\)，可用 \(\min(G_{11},W_0)\) 作为完整成本上端；这一步另付同盒 \(W_0\) 的单侧端点。[原空间转移与层自矩界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/946190d622748abfec4055559618339f0e83fca9/research/winding-channel-2026-12-04/math_tools/handoffs/2026-12-04/winding-channel/FACE.md)

## 热圆、真空与统计端点

单个读数或同根交乘积分内部独立随机数后是固定短弧的有界路径函数。长为 \(d\) 的支撑上，绝对值若小于 \(b\)，插入核由 \(bP^d\) 的正核逐点支配，算子范数至多 \(b\)。取长补弧的热迹并保留真空，即可用 \(b(S_{288-d}+S_{288})\) 支付圆到真空的绝对误差。程序保守取 \(d=18\)。另加 \(2\,10^{-12}(1+b)\) 的矩计算工作垫。32 条外链用 Student 整链工作模型，82 个坐标按双侧并集预算 .030，两个盒逐盒验收。短圆纯度本盒再付 .015。两盒分别用 8 层与 6 层原梯；冷热起步和旧梯往返状况仍是统计假设。完整原场热浴浮点误差与热化偏差没有严格概率控制。[逐项均值、冷热与端点](report.json) · [原分母及各独立风险](calibration.json)

