# 只取一种圆长，同时约束尾重和三圆差

## 1　共同分母

取实可分空间上的联合概率密度 $p(x,y)$。积分底固定为两个乘积因子，离散表可用计数测度。置
$$
 C(x,y)=\sqrt{p(x,y)},\quad B=CC^*,\quad
 \lambda_i=\lambda_i(B),\quad
 u=\operatorname{Tr}B^2,\quad v=\operatorname{Tr}B^3,\quad
 \mathcal E=\frac v{u^2}-1,\quad H=-\log u .
$$
$\lambda_i$ 降序、计重、和为一。取值为零的行不参加条件化。$B$ 正且迹类，$u>0$。若从概率表读数据，开根是逐元的。

对于有限周期 Wilson 格，取有对称非负核的正转移 $T$，保留原 Gauss 投影和普通全迹。在偶格步 $n$ 的热圆上取两张**完整对径片**，有
$$
 C=T^{n/2}/\sqrt{Z_n},\qquad
 u=Z_{2n}/Z_n^2,\quad v=Z_{3n}/Z_n^3,\qquad
 J=\log Z_n+\log Z_{3n}-2\log Z_{2n}=\log(1+\mathcal E).
 \tag{1}
$$
任意共同真空归一均相消。指定时间单位后，$n,2n,3n$ 改记作 $s,2s,3s$。这里的 $H$ 只表示二阶 Rényi 熵。以下上端只向 $n$ 层原场要数据，目标仍是同一横截面与裸参数的三个迹。失去完整片时必须付第 5 节的未读余项，禁止把粗表的逐元开根当完整 $C$。

## 2　两种不同方向的测量

在第一片 $X$ 上取固定分组 $S_1,\ldots,S_k$，$w_i=\Pr(X\in S_i)>0$。令 $\pi$ 为第一边缘，$\psi_x=\sqrt{p(\cdot|x)}$，$K(x,x')=\langle\psi_x,\psi_{x'}\rangle$，$0\le K\le1$。取独立同律的两份短圆。
$$
 d_i=E[1-K^2\mid X,X'\in S_i],\quad
 b_{ij}^2=E[K^2\mid X\in S_i,X'\in S_j]\quad(i\ne j).
$$

* **同组求小。** 在 $X,X'\in S_i$ 下，把原配对和交换 $Y,Y'$ 的联合密度记为 $P_i,Q_i$。亲和度 $\int\sqrt{P_iQ_i}=1-d_i$。用任何给四端后保两种路径平衡的公平标签更新，从真正原配对平衡根计其换号率 $a_i$，就有 $a_i\le\int\min(P_i,Q_i)\le1-d_i$。第一步在每组四端上比较正反总流，两侧分别不超过起始质量。故可用 $D_i=1-a_i$ 上控 $d_i$。提议可以运输未读路径，不能无代价重排四端。额外隐变量要有正确的两端边缘。无需假设实际内部扫已混合。
* **异组求小。** 另在第二片取任意共同读法 $Y\mapsto L$，允许噪声但须同一信道。设 $t_{iz}=\Pr(L=z\mid X\in S_i)$。交换前后的亲和度是 $b_{ij}^2$，只留两个 $L$ 后亲和度为 $(\sum_z\sqrt{t_{iz}t_{jz}})^2$。故可用 $a_{ij}=\sum_z\sqrt{t_{iz}t_{jz}}$ 上控 $b_{ij}$。也可用更细的共同报告。
* **为何分开。** 同组若改用粗读数，亲和度变大，损失变小，会给反向界。异组若把起始同组或异组的频率乘两次，亦会出错。$w_iw_j$ 在下节只乘一次。

令 $G_{ij}=\sqrt{w_iw_j}a_{ij}$ 对 $i\ne j$，$G_{ii}=0$。定义
$$
 m=\sum_i w_i^2,\qquad U=m-\sum_i w_i^2D_i,\qquad
 T_3=\operatorname{Tr}G^3=6\sum_{i<j<l}G_{ij}G_{jl}G_{li}.
$$

## 3　带符号的三阶估计

只要 $U>0$ 就有 $u\ge U$ 及
$$
\boxed{\displaystyle
 0\le\mathcal E\le
 \frac{\sum_i w_i^3-m^2+
 \sum_i(2m-w_i)_+w_i^2D_i+
 \sum_{i<j}(3w_i+3w_j-4m)_+G_{ij}^2+T_3}{U^2}.}
 \tag{2}
$$
还有 $\mathcal E\le1/\sqrt U-1$，可取小。第一项 $\sum w_i^3-m^2$ 是按 $w_i$ 抽样的质量方差，允许分组不等重。严格的联合上端须在同一参数区域做包围，不能只把每个 $w_i$ 换为上端。计算器对固定有理权和给定的逐项上端工作。

**证明。** 用 $B_{ij}=1_{S_i}B1_{S_j}$。对角块迹为 $w_i$，平方迹为 $w_i^2(1-d_i)$，非对角块 Hilbert–Schmidt 范数为 $g_{ij}=\sqrt{w_iw_j}b_{ij}$。置 $D=\sum w_i^2d_i$，$O=\sum_{i\ne j}g_{ij}^2$，得 $u=m-D+O$。把 $v$ 的三个指标按相同数目拆开。全同者至多 $\sum w_i^3(1-d_i)$，这里用 $\|B_{ii}\|\le w_i$。两个同者至多 $3\sum_{i<j}(w_i+w_j)g_{ij}^2$。三者互异时由 Hilbert–Schmidt 不等式上控为 $\operatorname{Tr}(g^3)$，$g$ 对角设为零。扣 $u^2$ 时保留线性项 $2m(D-O)$，剩下 $-(D-O)^2\le0$。只对系数为正的未知量用上端，得到 (2)。左端是按 $\lambda_i$ 抽样的 $\lambda_i/u$ 的方差。平凡上端来自 $\sum\lambda_i^3\le u^{3/2}$。

若 $w_i=1/k$，令 $d=\sum D_i/k$，$o=\sum_{i\ne j}a_{ij}^2/k$，$\tau=\sum_{i,j,l\ \mathrm{互异}}a_{ij}a_{jl}a_{li}/k$。则
$$
 \boxed{\displaystyle e^{-H}\ge(1-d)/k,\qquad
 e^J-1\le(d+o+\tau)/(1-d)^2.}                                   \tag{3}
$$
若没有逐组 $a_{ij}$，可用 $\tau\le\sqrt{k}\,o^{3/2}$。若每行和至多 $L$，则 $\tau\le Lo$。两式分别用对称矩阵的二范数不超过 Frobenius 范数或最大绝对行和。若 $D_i=d_i$ 且 $a_{ij}=b_{ij}$，已知确切 $o,d$ 时分母可换成 $(1-d+o)^2$，分子再扣 $(d-o)^2$。$\tau$ 不可无条件舍去，见[反例](REDTEAM.md)。

**固定熵预算下的逆向。** [分组引理](CLUSTER.md)证明 $C$ 对称半正定时，若 $H$ 有固定上端且 $J\to0$，存在有界数目的分组使 (2) 的右边也趋零。对任意固定标签族没有这种逆向保证。最优的同组原路径更新与局部刷新的差异仍要付费。

## 4　同一输入还有两种输出

记 $T_k=\sum_{l>k}\lambda_l$。每个 $B_{ii}$ 取一个首本征向量，不同组的向量正交。由最大部分迹和 $\lambda_{\max}(B_{ii})\ge\operatorname{Tr}B_{ii}^2/w_i$ 得
$$
 T_k\le\sum_i w_i D_i .
 \tag{4}
$$
这一步无需第二片标签或异组界。对 $D_i\le1/2$，还可将对应的 $D_i$ 替换成 $(1-\sqrt{1-2D_i})/2$，因为归一最大权 $r$ 满足 $r\ge1-D_i$ 且 $1-D_i\le r^2+(1-r)^2$。只用尾重不能消去前几根的相对失衡。先给一次播报，再追求有用的 $J$，应检查 (2)。

任取正整数 $h$，令 $e_h$ 为 $\lambda$ 的第 $h$ 个初等对称函数。记 $L_i(0)=L_i(1)=1$，对 $s\ge2$ 取
$$
 L_i(s)=\min\{D_i,\ D_i^{s-1}[s-(s-1)D_i]\}.
$$
有可只截到 $h$ 项的正系数上端
$$
 e_h\le [z^h]\prod_i\left(\sum_{s=0}^h
             L_i(s)\frac{(w_i z)^s}{s!}\right).
 \tag{5}
$$
证明用 $h! e_h=E\det[K(X_a,X_b)]_{a,b=1}^h$。对有限秩由 Cauchy–Binet，取增大正交投影后 Gram 矩阵按 Loewner 序增加，或对主子式展开用单调收敛。给各组个数后，Hadamard–Fischer 将全行列式上控为各组行列式乘积，各组独立。每组有 $s\ge2$ 行时，只保留第一对得期望 $\le D_i$。另一路由组内谱编号独立抽取 $s$ 次全异必使首编号出现至多一次，得到第二项。对 $h=k+1$，还可用 $e_h\le T_k/k!$，因为每个单项至少含一个尾编号，重复计只使上端变大。

<a id="5"></a>
## 5　读数与实际 Wilson 条件

第一片可用固定真规范不变标签。若取全部三轴带符号绕圈，普通纯 SU(2) 中三种独立中心翻转同时作用于两张片，单片标签等重，零迹集合须为零测。此时只要一个同组平均失败率与一个标签转移表。热圆整体真空归一保留。树规、零中心投影或不同参数会改变实验。

* 若知道同组条件下 $K^2$ 的精确积分，直接代入。否则用真实条件路径或原前缀上端。只在本组用上一包 [SWITCH](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12/SWITCH.md) 可控制亲和度。积分格化误差与路径混合误差各收一次。
* 同组选择是两独立根的条件事件。若先均匀选组再各抽一根，可恢复等重公式。先抽根再筛同组时组权为 $w_i^2/m$，非等重时应单列每组。
* 异组可只给标签。若没有第二片读数可取 $a_{ij}=1$。这会显著抬高 (2)，不能擅填零。若统计端点独立计费，需显式合并风险。这里没有把回溯点估当总体界。
* 用 [第 84 轮原序列](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96feca4698ab0d9e57f5c0ffef6a44db8cfaee83/research/physical-density84-2026-12-12) 的低温判据时，(1) 对应 $R=2s,t=s$ 的同横截面差。需要 $t\ll R$ 的读数时不能把这个等距三圆直接换成原长短圆。沿[多时长覆盖](COVER.md)或[单组三圆](PRESSURE.md)可接长差。必须在原直方体、原极限次序、同一提取上逐个核实。这里未证明该物理输入。
