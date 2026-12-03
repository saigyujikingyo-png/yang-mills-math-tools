# 三朝向的精确余项与移切口上端

这里复核[原 ANGLE 第 5 节](../angular-pairs/ANGLE.md)，再给一个可以用原 Wilson 反射配对直接排除整类试词的上端。下面 A、D 和成本都先按相同母词正权直和，内积对复词取实部。各格上的结论不调用连续旋转。

## 1　两种平方都要保留

普通偶热圆周长 \(2L\)，完整空间片 \(0,L\) 为 \(\zeta\)，时间链接按所在弧分配。正臂为 \([0,L]\)，负臂为 \([-L,0]\)。给定 \(\zeta\) 两条臂独立，条件律由反射互换。写
\[
 B=(F_{-1}-U_RF_1)/\sqrt2,\qquad b=E[B\mid\zeta],\qquad
 A=\|b\|^2,\qquad C=(D_{-1}+D_1)/2-D_0 .
\]
对负臂试词 Z，含任意确定系数，\(Z_c=E[Z\mid\zeta]\)，\(l=E\operatorname{Re}\bar Z B\)。则
\[
 2l-\|Z\|^2-C
 =A-C-\|b-Z_c\|^2-\|Z-Z_c\|^2 .                                  \tag{1}
\]
两项分别是边界上的逼近误差和臂内的条件噪声。若把成本改为
\(\|Z_c\|^2=E\operatorname{Re}\overline{\Theta_{\rm geom}Z}\, Z\)，其中 \(\Theta_{\rm geom}\) 反射布局并按约定变换标签，须把试词相应改为 \(Z_c\)。响应 l 不变。单份 Z 的成本仍是普通欧氏二阶矩。若正臂 B 正巧就是 Z 的镜像，投影检验会直接读出 A，没有独立信息。

固定 \(q\) 及 \(R>0\)，\(\theta=2\pi/q,\ T=R\cot\theta,\ d=R\tan(\theta/2)\)。只取 T 足够大的 q。沿原序先细化再扩盒，空间差位移趋 R，两个簇内位置和张量标签都要旋转。左端反射后再作整体 \(-\theta\) 旋转时
\(R_{-\theta}\Theta_t=\Theta_tR_\theta\)，故左端原 \(-\theta\)、右端原 \(+\theta\) 都回到 0。中心向量 \((T,R)\) 转为 \((T+d,0)\)。所以
\[
        A-C=D_0(T)-D_0(T+d)=E_0,\qquad
        \frac{E_0}{dD_0}\longrightarrow\Delta,\qquad
        \frac{2Td}{R^2}\longrightarrow1.                           \tag{2}
\]
最后两个极限在 q 增大时成立。谱论一步使用原垂差、低窗检测、正权一致总质量、指定相连续性和满支撑，详见[上游前提](../angular-pairs/ANGLE.md)。缺逐相传递时只读混合可见谱底。固定原格不可提前写 \(D_0(T+d)\)。式 (1) 和 (2) 确认原 (7)–(8) 的方向和因子。

## 2　上端只读一个移后的反射配对

令 r 为正格步，B 的整个支架在 \([0,L-r]\) 中。Z 只读 \([-L,-r]\)，含端片上的空间边，不能使用穿越 \(-r\) 的时间边或来自 0 片的随机系数。令
\[
 \zeta_r=(X_{-r},X_{L-r}),\quad b_r=E[B\mid\zeta_r],\quad
 A_r=\|b_r\|^2=\langle\Theta_{-r}B,B\rangle .
\]
Z 位于原负弧和新负弧 \([-L-r,-r]\) 的交集，所以
\[
        l=\operatorname{Re}\langle Z,b\rangle
         =\operatorname{Re}\langle Z,b_r\rangle,\qquad
        2l-\|Z\|^2\le\min(A,A_r).                                   \tag{3}
\]
没有断言两对片的条件信息嵌套。热圆上的 \(A_r\) 可大于 A。移一格给双时间 \(1,2\) 的矩阵是 \(v_4,v_5,v_6\)，其中 \(v_5=v_3,v_6=v_2\) 在八层圆上成立。此上端覆盖支架允许的任意非线性试词及空间范围。

## 3　多份独立负臂与调和平均

给定原 \(\zeta\)，取 k 条同分布、彼此独立、与正臂独立的真实负臂。每条上用同一 Z 后平均。成本、最优倍数下的上端为
\[
 \begin{split}
 K_k&=K_c+(K-K_c)/k,\quad K_c=\|Z_c\|^2,\quad K=\|Z\|^2,\\
 2l-K_k&\le l^2/K_k\le
 \min\left(A,\frac{k A A_r}{A+(k-1)A_r}\right).
 \end{split}                                                       \tag{4}
\]
若有零分母，响应为零并取相应零上端。证明是 \(l^2\le AK_c,\ l^2\le A_rK\)。后一条逐臂使用 (3)，前一条用原边界条件期望。不同确定线性组合可在臂置换下平均，二次成本只会下降，等价于每臂同一平均词。一般 k 臂的非线性联合试验不在本上端内。把同一路连续扫 k 次当独立臂会漏掉协方差。计算 (4) 的成本只需原单圆上的 K 和反射交乘 \(K_c\)，[两盒实算](WILSON.md)没有假定内扫相互独立。

## 4　对固定物理缓冲的排除线

固定 r 的物理极限，格上取相应整数步，先完成固定 q 的原配对提取。在 OS 空间里，移切口等于两臂各增加 r 的传播，原角及 R 均不变。于是
\[
       A_r=\|e^{-rH}b\|^2\le e^{-2r\Delta}A.
\]
此处极限中的 b 指 OS 向量，不要求有限格条件律本身收敛。由 (4)，对任何固定 k，
\[
     R_k-C\le\frac{k E_0-(e^{2r\Delta}-1)C}{k+e^{2r\Delta}-1},
      \qquad R_k=2l-K_k .                                          \tag{5}
\]
该式对格上试词变化也有效，左侧用同一齐次行的原上极限。若 \(C/(dD_0)\to\ell\) 有限，
\[
 \limsup\frac{R_k-C}{dD_0}
     \le \frac{k\Delta-(e^{2r\Delta}-1)\ell}{k+e^{2r\Delta}-1}.        \tag{6}
\]
若 \(\Delta>0\)，\(\ell\ge k\Delta/(e^{2r\Delta}-1)\) 即不能给正线。更易检查的排除条件是 \(\liminf C/(dD_0)\ge k/(2r)\)，对任何未知正隙均适用。若 \(\Delta=0\)，原 (1)–(2) 已阻止正线。式 (5) 无须余项比有极限。相反，若读数达 \(\delta>0\)，则 \(\Delta\ge\delta\) 且沿通过子列有
\[
 \limsup C/(dD_0)\le
    k(\Delta-\delta)/(e^{2r\Delta}-1)-\delta .
\]
以上可把 \(dD_0\) 换为 \(R^2D_0/(2T)\)。不把 \(r=a\to0\) 与固定 r 的排除线混用。

当 \(\ell\) 有限时，移切口的谱上端在目标量级还是精确的。高度 3 处两个旋转词差的总质量有统一上界。高于 \(\Delta+\epsilon\) 的 A 尾除以 \(dD_0\)，用低于 \(\Delta+\epsilon/2\) 的原始零朝向正质量作分母，所得为 \(O(T e^{-\epsilon T/2})\)。低窗中指数只误差 \(2r\epsilon\)，而 \(A/(dD_0)\) 有界。先让 T 增大再缩小 \(\epsilon\)，便有
\((A_r-e^{-2r\Delta}A)/(dD_0)\to0\)。这一步没有给局部试词的可达性。一个可达模型与有限宽度的必要代价见[四维对照](PACKET.md)。
