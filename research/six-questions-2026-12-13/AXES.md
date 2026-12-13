# 同一只普通长方盒的两轴首权比

本页是优先给主控的接口。**只需一个形状的原作用**。短轴的单片试验要付真实未读路径，长轴的上端允许只留有限标签。上下方向不可交换。

## 1　有限格上的真空归一消去

取普通各向同性周期盒，轴长 $s,X,Y,Z$，均取对齐格距，$X,Y,Z>s$。对径测量要求所取方向格步为偶。保持全部 Gauss 及电通量部门。记以 $a$ 轴为时间的真空归一对数迹为 $S_a$，在同一真实矩形上两张对径片的联合密度为 $p_a$。定义
$$
 C_a=\sqrt{p_a},\qquad \lambda_a=\|C_a\|^2=e^{-S_a}.
$$
开根逐元，范数为算子范数。因 $p_a(x,y)=T_a^{n_a/2}(x,y)^2/Z$，最大奇异值平方就是首个**编号**的热概率。真空有重数时不合并。$Z$ 是原长方盒的一份配分数。

固定同格裸作用，$p$ 另记每物理四体积的对数配分密度。定义
$$
 B(r)=rYZ[p(\infty,r,Y,Z)-p(\infty,\infty,Y,Z)],\quad
 e(s)=s[p(s,\infty,\infty,\infty)-p(\infty,\infty,\infty,\infty)] .
$$
$B(r)$ 是长横轴 $L$ 上 $S_r/L$ 的极限，故非负、不增且凸。普通轴交换给
$$
 \boxed{S_s-S_X=\log(\lambda_X/\lambda_s)=X B(s)-sB(X)\ge0.}     \tag{16}
$$
两个方向各自的减法不同。等式来自在同一 $\log Z$ 中减去相应时间轴趋无限的体积项，即该轴的首根对数乘本轴长度。

第一轮用 $B(X)\le B(s)$，逐次放开三个横轴，后两次忽略反向的非负热迹，得
$$
 e(s)\le\frac{\log(\lambda_X/\lambda_s)}{(X-s)(Y-s)(Z-s)}.        \tag{17}
$$
细节是 $S_s/(XYZ)\ge (1-s/X)B(s)/(YZ)+S_X/(XYZ)$。先把 $S_X$ 留在左侧，再令已放开的横轴趋无限，另两轴分别用同式。此处不需要谱隙或构造唯一性。在另有 $r B(r)$ 单调不增的共同实形状表上，分母还可换成 $\prod_{l=X,Y,Z}(l-s^2/l)$，不把这一加强套给任意裸格。换轴与放开本身见主控[第 85 轮 RECTANGLES (X1)–(X5)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/RECTANGLES.md)。本页另给上端、锐度和误差。

## 2　短轴只换一个端点

取任意归一短轴单片概率密度 $q$。用 $x,y$ 表示一份短轴真实两片，$x'$ 表示一张独立试验片。记 $P=p_s(x,y)q(x'), Q=p_s(x',y)q(x)$。直接配方得
$$
 G_s(q)=\operatorname{Aff}(P,Q)
       =\|C_s^*\sqrt q\|^2,\qquad
 \lambda_s=\sup_q G_s(q).                                        \tag{18}
$$
取非负首奇异向量的逐点平方可达。$q$ 取原单片边缘 $\pi$ 时，$G_s(\pi)=E_{x,x'\sim\pi}K(x,x')\ge u$，$K$ 与 $u$ 见 [GATE](GATE.md)。这是不弱于直接纯度的可选下端。更一般地，取一组 $D$ 的条件边缘，有 $G_s(\pi|D)\ge\pi(D)(1-d_D)$，只须一组就能试。也可取有已知权的外场试验密度。

给定三片，真实内场与标签按公平先验保条件平衡。从 $P$ 的真实根出发，任意此类一次换号概率 $g$ 均满足
$$
 0\le g\le\int\min(P,Q)\le G_s(q).
$$
可把比较的两种扩充密度写成 $W(x,y,\xi)q(x')$ 与 $W(x',y,\xi)q(x)$。若 $q$ 来自第二份原场，其余变量也要保留。两态共用一份归一。若只原地换号，接受率按**完整**权比截一，不能当作已积分的端片比。采用 [SWITCH (1)–(2)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12/SWITCH.md)，可对 $z^2:1$ 的先验作 $4/\pi$ 加权的 $K_z^*K_z$ 正向换号积分，以 $g$ 下控 $G_s(q)$。精确条件重抽时亲和度取等。真实有限步通常损失，分母同原试验律。本文没有假定已能高效做条件更新。

## 3　长轴只收一个上端

以共同细度或不同细度的两张分组表读取长轴两片。令
$$
 L_{ij}=\sqrt{\Pr_{p_X}\{x\in A_i,y\in B_j\}},\qquad U_X=\|L\|^2.
$$
分块 Cauchy–Schwarz 给 $\lambda_X\le U_X\le1$。确实，双线性配对在每个块上至多为 $L_{ij}$ 乘两边函数各自的块二范数。把这些块范数组成单位向量即可。相同结论允许各端先独立加噪，因为把噪声的条件密度开根附在两端是等距嵌入。共享噪声须先固定后比较，或另行证明。

因此
$$
 \boxed{\quad e(s)\le
   \frac{\log(U_X/g)}{(X-s)(Y-s)(Z-s)},\qquad 0<g\le G_s(q).\quad} \tag{19}
$$
只对理想端点实验，有
$\log(\lambda_X/\lambda_s)=\inf_{\text{有限分组},q}\log(U_X/G_s(q))$。
证明见下一节。此式比较同一盒两个方向，**没有**在两张不同的新格上选最有利端点。若有多个长轴上端可取小，统计时仍须给联合事件。若 $g>U_X$，输入合同或误差区间不相容，不得把负数截成零作为证书。

以均匀 $k$ 个长轴标签为例，若联合表为 $r(i^{-1}j)/k$，则
$U_X=(\sum_j\sqrt{r(j)})^2/k$，因为非负矩阵行列和相同。若短轴也有 $k$ 个等重标签且测得一组 $d_D\le d$，可用
$$
 \log(U_X/g)\ \text{这笔费用可取为}\quad
 2\log\sum_j\sqrt{r(j)}-\log(1-d).
$$
两边的 $k$ 恰好相消，毋须各自先逼近单真空。对于任意成对等重标签，令 $p(i,j)=t_{ij}/k$，若两方向逐行开根和至多 $L_1,L_2$，则 $U_X\le L_1 L_2/k$。给定全部一侧标签，按次序预测另一侧每个大小为 $r_j$ 的符号。若第 $j$ 步每个真实历史的误码率至多 $\epsilon_j\le1-1/r_j$，逐步按最后一位求和，得
$$
 L_1\le\prod_j(\sqrt{1-\epsilon_j}+\sqrt{(r_j-1)\epsilon_j}).
$$
反向另付。平均误码率不能直接当逐历史的最大值。

## 4　有限精度与只有一张表时的补偿

两张片上每条坐标取有限乘积分区。在每个联合格内，若把其中一条坐标移到同格任意另一值时 $\log p_a$ 的变化至多 $\omega_e$，令
$$
 B_a=2\sum_e\log\cosh(\omega_e/4)\le\sum_e\omega_e^2/16 .
$$
这里两片都在求和内。则
$$
              U_a e^{-B_a}\le\lambda_a\le U_a.                  \tag{20}
$$
对格内的正密度 $r$，若 $\sqrt r$ 落在 $[l,h]$，则 $E\sqrt r/\sqrt{E r}\ge2\sqrt{lh}/(l+h)$，由 $(\sqrt r-l)(h-\sqrt r)\ge0$ 和算术几何平均得出。逐坐标公开该格中的点，后续坐标积分保留相同比值界。相对于格内乘积底的条件亲和度每步至少 $\operatorname{sech}(\omega_e/4)$。沿条件积分相乘即可。把 $C_a$ 对归一格指示函数双侧压缩，其元素至少 $L_{ij}e^{-B_a/2}$。用 $L$ 的非负左右首向量，证毕。一般 $L^2$ 密度也可用增细乘积格的条件期望收敛和 $(\sqrt x-\sqrt y)^2\le |x-y|$ 证明上节的下确界。

普通四维 SU(2) Wilson 取半迹，周期至少四，未定规的原片每根边只有六个入射面。半迹对单位四元数弦长是 1-Lipschitz。因此原密度逐边振幅为 $6\beta\,\mathrm{diam}_e$ 的上端，积分全部未读场后仍成立。可用 $B_a\le(9/4)\beta^2\sum_e\mathrm{diam}_e^2$。一般紧群须代回实际表示、迹归一和每面振幅。这个粗估计算上端不需要高精度分组，只有把同一粗表用作下端才付 $B_a$。

若短轴只测了分组，也可取 $g=U_s e^{-B_s}$ 代入 (19)。等价地，可直接用其首左向量构造格内常数的 $\sqrt q$。若两表元素在联合概率区间内，直接用逐项上端、下端矩阵和非负向量计算。上端可用任意严格正 $w$ 的 $\max_i(LL^*w)_i/w_i$，下端用 Rayleigh 商。[程序](spectrum.py)接收概率上下表。单根未读振幅导致总误差随片面积增加。一般需要指数个格子，有限误差不代表实际取样可达。

## 5　哪一个极限得到谱底

设保持十月原构造的同一裸参数选择，固定物理形状后先在每个原盒细化，再沿原提取扩盒，最后才取 $s\to\infty$。取辅助盒 $X(s),Y(s),Z(s)>s$，对每个固定 $s$ 同一盒完成 (19) 的上端。令 $D(s)$ 为该完整右端按上述前两步取双下极限。若[第 84 轮的支撑相下端及压力比较](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/96feca4698ab0d9e57f5c0ffef6a44db8cfaee83/research/physical-density84-2026-12-12/math_tools/handoffs/2026-12-12/physical-density84/README.md)成立，则每个支撑相
$$
                  \Delta_\xi\ge
                 \limsup_{s\to\infty}\frac{\log(1/D(s))}{s}.    \tag{21}
$$
因为每个给定格上有 (17)–(19)，固定 $s$ 的双下极限不小于原 $j_*(s)$。须对整笔差取同列极限，不能对 $U_X$ 和 $g$ 分别择优。只给单个有限盒的比值不够。这里给的是同源可测化，不声称在真实连续格族上已有正指数。

## 6　相同的两轴因子可以直接约去

若两轴核各自分解为 $C_a^0\otimes D$，$\|D\|_{\rm HS}=1$，同一 $D$ 使 (16) 的比值完全不变。若长轴把这个因子全抹去而短轴保留真实根，下端再理想也会在 (19) 的对数中多付 $-\log\|D\|^2$。一例为逐项严格正的 $D\propto m^2 I+\mathbf 1\mathbf 1^*$，额外费用渐近 $\log m$。实际 Wilson 中必须证明因子化或控制相对误差。只见相同的热迹口径不能自行消去未知场。
