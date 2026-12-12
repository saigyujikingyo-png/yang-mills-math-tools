# 一步预测微分的二阶费用

沿用 [SOURCE](SOURCE.md)、[FRAME](FRAME.md) 的真实核和扣除粗规范运动的微分 \(M\)。取固定常数 \(C_0\) 充分大。给定原细场，令 \(I\) 为任何一组细边，使每根边的半宽 \(r_g\) 邻域各自存在某个框架，其中所有边距一至多 \(a\)，
\[
             C_0 H\le r_g\le(\text{细格周期})/5,\qquad
                      J^4 L a\le c_0 .
\]
这里 \(c_0\) 为充分小的常数。若所有受影响的补丁及连接道已经有同一小规，可以只用该共同小规假设，省去半径条件。取 \(P_I\) 为这些细边的坐标投影，则
\[
 \boxed{\qquad
    \|M P_I\|_{\ell^2\to\ell^2}^2
         \le \frac{1+\Delta}{L^2},\qquad
        \Delta=C_G\big[(J^4L a)^2+(H/r_g)^2\big].
       \qquad}                                                     \tag{224}
\]
在共同小规情形可去掉第二项。只有半宽 \(5H\) 的小规时，下面第 2 节还给较弱但无需拼接的一阶上端 \(L^{-2}(1+C_G J^3 L a)\)。输出可再按任意粗边子集正交投影。证明保留卷积平均的方差，并使用 \(J\) 重卷积在每个模 \(L\) 余数类中的一阶矩。

## 1　卷积的三个恒等式及差分

令 \(X\) 为取 \(w\) 的偏移，\(Y\) 为独立均匀于 \(\{0,\ldots,L-1\}\) 的整数。此处概率仅为确定求和的简写。每个模 \(L\) 余数 \(r\) 有
\[
       \Pr(X=r\bmod L)=L^{-4},\qquad
       E[X\,{\bf1}_{X=r\bmod L}]=0,\qquad
                        \max_x w(x)\le C L^{-4} J^{-2}.            \tag{225}
\]
前两式因 \(X\) 为 \(J\ge2\) 个均匀格盒变量的和，给定总余数后每个加数仍为原均匀律。末式按四个坐标独立卷积，在一维对特征函数
\(\varphi(u)=\sin(Lu/2)/(L\sin(u/2))\) 用 Fourier 反演。对 \(|u|\le\pi/L\)，由两份独立加数的差及 \(1-\cos v\ge2v^2/\pi^2\) 得 \(|\varphi(u)|^2\le1-cL^2u^2\)。对 \(\pi/L\le |u|\le\pi\)，\(|\varphi(u)|\le\pi/(L|u|)\)。积分 \(|\varphi|^J\) 至多 \(C/(L\sqrt J)\)，得 (225)。

相邻粗移位的 \(w\) 的重叠质量有共同正下界。两个加数在被移方向的卷积为三角分布，与移 \(L\) 的版本有至少固定正质量的交，直接在两个峰的中间四分之一带相加即可，\(L=3,5,7\) 也由三角分布正项给出。其他坐标相同，后续与任意概率分布卷积只增重叠。再加独立 \(Y\hat i\) 亦然。

先在一个共同小规中对细边左旋表 \(u\) 定义
\[
       A_{s,i}(X,Y)=L u_{s+X+Y\hat i,i},\quad
       v_{s,i}=E A_{s,i},\quad
       F^2=L^{-2}\sum_e |u_e|^2,\qquad
       S=\sum_{s,i} E|A_{s,i}-v_{s,i}|^2.
\]
此处 \(S\) 专指这组确定向量的方差和。由 (225)，
\[
          \sum_{s,i} E|A_{s,i}|^2=F^2,\qquad
                  \sum_{s,i}|v_{s,i}|^2=F^2-S .
\]
对相邻粗起点的均值，以上述重叠测度积分其平方差，分别加减同一根被抽中细边的值，得
\[
    \sum_s |v_{s+L\hat j}-v_s|^2\le C S,\qquad
    \sum_s |v_{s+L h}-v_s|^2\le C |h|_1^2 S\quad(h\in\mathbb Z^4),   \tag{226}
\]
其中 \(v_s\) 合并四个方向。第二式由第一式沿粗路求和及平移不变的计数测度得到。

还需覆盖整补丁的均方差界，
\[
         \sum_s H^{-4}\sum_{(x,i)\subset P_s}
                   |L u_{x,i}-v_{s,i}|^2\le C J^2 S.                \tag{227}
\]
令 \(s(x)\) 是细点 \(x\) 所在的居中 \(L\) 盒的粗点，\(L\) 为奇数。取 \(x=s+X+Y\hat i\)，则 \(s(x)-s=Lh\) 中 \(h\) 只依 \(X,Y,i\)，\(|h|\le C J\)。用 (225) 和 (226)，先得
\[
        L^{-4}\sum_{x,i}|L u_{x,i}-v_{s(x),i}|^2\le C J^2 S .
\]
每个 \(x\) 在 \(O(J^4)\) 个补丁中，乘 \(H^{-4}\) 求和仍为所需上端。把 \(v_{s(x)}\) 换成 \(v_s\) 时，按补丁内相对位置平均，每个位置使用 (226) 一次，无须另乘补丁的点数。这就给 (227)。

## 2　保留 Jensen 方差

由 [FRAME (220)](FRAME.md)、(225) 和每条细边的补丁重叠次数 \(O(J^4)\)，有
\[
 \begin{split}
   \left(\sum_s E|\delta_s(X)|^2\right)^{1/2}
                      &\le C J^2 F,\\
   \left(\sum_s E|\delta_s(X)-X\cdot v_s/L|^2\right)^{1/2}
                      &\le C J^3\sqrt S+C d J^2 F .                 \tag{228}
 \end{split}
\]
均匀补丁的二范数改为 \(w\) 二范数至多乘 \(CJ\)，来自 \(|P_s|\max w\le C J^2\)。第一式在均匀平均下由 \(H^{-2}\sum_s\sum_{e\subset P_s}|u_e|^2\le C J^2 F^2\) 开方得到。第二式在 (220) 代入 \(v_s\)，用 (227) 得均匀费用至多 \(C J^2\sqrt S+C d J F\)。最后取 \(w\) 均值零投影使 \(\eta_s^0\) 换为 \(\delta_s\)，且 \(E X=0\)，不会放大误差。

写 (222) 的 \(P_b=E P_b(X,Y)\)，其中样本为 \(A_{s,i}\) 先经精确的前缀伴随旋转、再右乘 \(\Omega_X\)、再作 Lie 正交投影。故
\[
        |P_b(X,Y)|\le |A_{s,i}(X,Y)|,\qquad
        |P_b(X,Y)-A_{s,i}(X,Y)|\le C d\,|A_{s,i}(X,Y)|.
\]
因此总样本方差至少为 \(S/2-C d^2F^2\)，由均值零投影及 \(|x+y|^2\ge |x|^2/2-|y|^2\) 即得。于是
\[
     \sum_b|P_b|^2\le F^2-S/2+C d^2 F^2,\qquad
       \|P-v\|_2\le C d F,\qquad \|E_{\rm frame}\|_2\le C d J^2 F .  \tag{229}
\]
记 \(E_{\rm frame}=(E_b)_b\)，末式由 (223)、(228)。若只需一阶界，无须共同小规。只使用第一种样本范数收缩、(225)、(220) 的第一式以及 (223)，它们在各个局部小规中分别成立，计数只用 \(|u_e|^2\)。再乘 \(\|\mathsf H_b^{-1}\|\le1+C d^2\)，得所述一阶界。

## 3　首阶交叉项的相消

仍先使用共同小规。由 (229) 只需控制
\(\sum_b\langle v_b,E_b\rangle\)。在 (222) 的 \(E_b\) 中，把 \(\delta_s(X),\operatorname{Ad}_{Q_b}\delta_t(X)\) 都换成 \(X\cdot v_s/L\)。按 (228)、\(|Q_b-I|\le Cd\)、(226) 及 \(|X|/L\le C J\)，两项的合并二范数误差至多为
\[
                     C d J^3\sqrt S+C d^2 J^2 F.
\]
其中把 \(v_t\) 换成 \(v_s\) 的费用是 \(C d J\sqrt S\)。随后把 \(\Omega_X-I\) 换为
\[
         \phi_s(X)-\phi_t(X)+
                 \sum_{r=0}^{L-1}A_{s+X+r\hat i,i}^{\rm link}-q_b,
\quad
 \phi_s(x)=\Pi(h_s(x)-I),\
 A_e^{\rm link}=\Pi(U_e-I),\quad q_b=\Pi(Q_b-I).
\]
每项替换误差 \(O(d^2)\)，来自路径乘积的二阶余项和单位元附近的非切部分，使用 \(|U_e-I|\le a\) 及 \(L a\le d\)。与 \(X\cdot v_s/L\) 相乘后配 \(v_b\)，额外总费用至多 \(C d^2 J F^2\)。剩下确切的首阶项是
\[
  \sum_{s,i,j} E_X\frac{X_j}{L}
        \left\langle [v_{s,i},v_{s,j}],\
             \phi_s(X)-\phi_{s+L\hat i}(X)
               +\sum_{r=0}^{L-1} A^{\rm link}_{s+X+r\hat i,i}-q_b\right\rangle .
                                                                    \tag{230}
\]
这里用伴随不变内积，\(E_X\) 表对确定权 \(w\) 求和。

* \(q_b\) 项精确消失，因为 \(E X=0\)。
* 站点项将粗位移移到括号系数。由 (226) 和 \(\|v\|_2\le F\)，对任意固定 \(h\) 有
\[
      \sum_s |[v_{s+Lh,i},v_{s+Lh,j}]-[v_{s,i},v_{s,j}]|
                                    \le C |h|_1 F\sqrt S .
\]
取相邻位移，配 \(\max|\phi_s|\le C d\) 和 \(|X|/L\le C J\)，得 \(C d J F\sqrt S\)。
* 路径项对固定 \(r,i,j\)，令 \(x=s+X+r\hat i\)。在括号系数中减去 \([v_{s(x),i},v_{s(x),j}]\) 不改变总和。确实对每个 \(x\)，所有 \(s,X\) 的 \(w(X)X_j\) 加权和按 (225) 正是零。对固定 \(X,r\) 再看 \(s(x)-s\)，它是至多 \(C J\) 步的共同粗位移。故按上式，乘 \(\max|A^{\rm link}|\le a\)、\(|X|/L\le C J\)，并对 \(L\) 个 \(r\) 求和，共付 \(C a L J^2 F\sqrt S\)。

于是
\[
       |\langle v,E_{\rm frame}\rangle|
                       \le C d J^3 F\sqrt S+C d^2 J^2 F^2.
\]
将 \(v\) 换回 \(P\) 的费用由 (229) 至多 \(C d^2 J^2 F^2\)。用 \(2C d J^3 F\sqrt S\le S/2+C' d^2 J^6F^2\)；再加 \(\|E_{\rm frame}\|_2^2\) 及 \(\mathsf H_b^{-1}\) 费用，得
\[
                 \|M u\|_2^2\le (1+C d^2J^6) F^2 .
\]
这里 \(d^2J^6\le C(J^4 L a)^2\)。若小规只在受影响的补丁及连接道上成立，先将该小规域外的细连接设为一，将 \(u\) 在原非支撑处设为零。这只用于上式的确定性证明，(221) 在受影响的所有键上保持，其他键的方向本来就为零。可把在某个 \(v_{s,i}\ne0\) 处所需的临近补丁一起包含，半宽 \(5H\) 的余地足够。

## 4　从共同小规到相互不一致的局部小规

在原细格坐标中令 \(A=M P_I,\ B=A^*A\)。由第 2 节的一阶界，\(\|B\|\le C/L^2\)。由于 (221) 的支撑，\(B\) 只连接距至多 \(C_1 H\) 的细边。取实函数 \(\theta_\lambda\) 使
\[
          \sum_\lambda\theta_\lambda(e)^2=1,\qquad
     \operatorname{diam}(\operatorname{supp}\theta_\lambda)\le r_g/2,
              \qquad \operatorname{Lip}(\theta_\lambda)\le C/r_g .
\]
可用周期平台帐篷的乘积并按平方和开方归一，选间隔在 \(r_g/40\) 到 \(r_g/20\) 之间的网点，支撑半径 \(r_g/8\)。重叠次数有界，每个 \(O(H)\) 邻域也只遇有界多个支撑。对每个 \(P_I\theta_\lambda u\ne0\)，取其支撑中的一根可动边。由其半宽 \(r_g\) 的小规和 \(C_0\) 足够大，所有受此方向影响的区域有共同小规。故可用第 3 节的二阶界。

对原方向与分片后的平方和，以 \(\theta_\lambda\) 仍表示乘法算子，差算子为
\[
          B-\sum_\lambda\theta_\lambda B\theta_\lambda
                           =\tfrac12\sum_\lambda[\theta_\lambda,[\theta_\lambda,B]].
\]
其算子范数至多 \(C(H/r_g)^2\|B\|\)。具体地按细边基点分半宽与 \(H\) 可比的立方块，每个块仅与有界多个块相连。对一对相连的块，在两次交换子中均可将 \(\theta_\lambda\) 减去其在同一参考点的值。两块上剩余乘法范数均至多 \(C H/r_g\)，故该块对的算子范数至多 \(C(H/r_g)^2\|B\|\)。仅需对触及该块对的有界多个 \(\lambda\) 求和。最后对块的有限邻接关系作 Cauchy 即得总算子界，没有按块内边数付费。与分片上端合并即为 (224)。
