# 真实时间管的绝对值和估计，不收首末片差

本页对[真实 Wilson 小盒](WILSON.md)的更新给出另一条方差界。它适用于 [BLOCK](../coherent-tube/BLOCK.md) 的相邻两片读数，允许时间窗长 \(b=\lceil\beta\rceil\)。不要求已知首末片逼近，不付 \(O(ba)\) 的端点误差。

## 1　整段读数及覆盖

采用基本 \(SU(2)\) 和 [BLOCK](../coherent-tube/BLOCK.md) 约定。记 \(L=R/a\) 为空间格长。设
\[
 F=\frac1b\sum_{j=0}^{b-1} h_j(w_j),\qquad
       p_{j,e}=|\partial_e h_j|,\qquad
       g_e=\sum_{i=0}^{b}|\nabla_{i,e}F|,\qquad
       D=\frac1{b\beta}E\sum_{j,e}p_{j,e}^2 .                     \tag{28}
\]
\(e\) 包含切口标号，\(X_e,Y_e\) 是同一片内框架下的一对空间链接，\(w_e=X_e+Y_e\)。\(h_j\) 对各片共同顶点框架不变，求导相对环境四元数坐标。若只在和变量的实际范围上定义，需给光滑延拓。原高斯平滑读数已有该延拓。切口的时间方向在两缝相反，应用下文时均沿向外方向计。对每列取梯度模长无须跨时间统一空间框架。直接链式法则给
\[
  |\nabla_{i,e}F|\le b^{-1}(p_{i,e}+p_{i-1,e}),\qquad
  E_{\rm abs}(F):=\frac1{4\beta}E\sum_e g_e^2
      \le D,\quad
  \frac b{4\beta}E\sum_{i,e}|\nabla_{i,e}F|^2\le D .               \tag{29}
\]
越界的 \(p\) 取零。最后两个上界分别由直接合计 \(2b^{-1}\sum_j p_{j,e}\) 及先按层用平方和得出。对 [BLOCK (3)–(4)](../coherent-tube/BLOCK.md) 中的读数有
\(D\le b^{-1}\sum_j D_j\le(C_0-C_b)/(4b)\)。

选空间盒边长 \(2\le r\le\beta^{1/1000}\)，三轴同长。时间分成相邻的 \(\tau\) 步段，\(3\le\tau\le\beta^{1/1000}\)，每段在相邻端点冻结切向空间边，长度不足一段的尾部全冻结。第一个时间端点为片 0。空间上在各轴放互不交的长 \(r+1\) 的顶点区间，余下不足一段者留空，取三轴直积。两缝同时处理，假定各自时间管互不接触。相邻时间盒仅共用冻结空间片。各盒内把所有边界切向边冻结，其他边动态。对这些盒独立作 [WILSON 第 3 节](WILSON.md) 的辅助激活，\(\mathscr F\) 记录选择和冻结信息。那里 \(m=\max(r,\tau)\)，无须将整管的 \(b\) 代入局部图的角度及 Hessian 估计。

对空间盒 \(B\)、方向 \(l\)，记 \(g_{Bl}^\circ\) 为 (28) 的 \(g\) 限于这一盒的动态空间边列，且时间只在对应活跃时间盒的严格内层求和。集合指示只选取已有导数。没有对选择规则求导。\(A_{Bl}\) 是 [WILSON 第 1 节](WILSON.md) 的三维标量格 Laplace。则
\[
 \boxed{\displaystyle
 E\operatorname{Var}(F\mid\mathscr F)
 \le {1+C\beta^{-.017}\over 2\beta}
        E\sum_{B,l}\langle g_{Bl}^\circ,A_{Bl}^{-1/2}g_{Bl}^\circ\rangle
                  + C\beta^{-.036}D .}                            \tag{30}
\]
所有常数与层数、空间体积无关。右侧也可逐项把 \(g^\circ\) 换成 \(g\)。末项中没有读数范数。若 \(b=\lceil\beta\rceil\)，第一项可以由 \(C r E_{\rm abs}(F)\le C r D\) 上控，但第 4 节给出保留空间频率的另一种形式。

## 2　时间键导数中的小因子

固定第 \(j\) 步的时间键 \(T(v)\)，写 \(Y_e=T(v)Z_e T(u)^{-1}\)，其中 \(e=(v,u)\)。逆向入射边按同一公式。对单位 Lie 代数方向 \(H\)，定义 \(\mathcal R_{v,H}P_e\) 在出边为 \(H P_e\)，入边为 \(-P_e H\)，其他边为零。变动 \(T(v)\mapsto e^{sH}T(v)\) 的导数为
\(\sum_{e\ni v}\partial_e h_j[\mathcal R_{v,H}Y_e]\)。由于共同规范不变，
\(\sum_{e\ni v}\partial_e h_j[\mathcal R_{v,H}(X_e+Y_e)]=0\)。
于是
\[
   \nabla_{T(v),H}h_j=
       \tfrac12\sum_{e\ni v}\partial_e h_j[
                          \mathcal R_{v,H}(Y_e-X_e)] .              \tag{31}
\]
对每根动态时间键，所有相邻电面都落在同一盒内，包括时间端片上的空间边。若盒活跃，则这些链接在 [WILSON (22)](WILSON.md) 的框架内到一的距离至多 \(C\beta^{-.019}\)，冻结的切向边还满足更小的边界阈值。故
\[
          |\nabla_{T_j(v)}F|^2
       \le C b^{-2}\beta^{-.038}\sum_{e\ni v} p_{j,e}^2 .           \tag{32}
\]
式 (31) 是原紧群上真实的导数恒等式。没有将时间键设为一后丢掉它的导数，也没有对每个 \(h_j\) 的空间导数单独取和来代替 \(g\)。

## 3　条件 Poincaré 和空间核

固定活跃标志和冻结数据。[WILSON (23)–(24)](WILSON.md) 的白化负对数 Hessian 至少为 \((1-C\beta^{-.017})I\)。径向 Hessian 非负。由 [BARRIER (12) 及稠密性](BARRIER.md) 直接用全坐标 Poincaré，得到
\[
 \operatorname{Var}(F\mid\mathscr F)
    \le (1+C\beta^{-.017})
       E\Big[\sum_{\text{活跃盒}}\langle\nabla_A F,Q^{-1}\nabla_A F\rangle
                                      \ \Big|\ \mathscr F\Big] .
\]
各活跃盒的随机内点规范不改变 \(F\)，故无需在那部分变量上求导。指数坐标的左平凡化导数是沿参数的伴随旋转平均，范数至多一。换回原边坐标时每次导数带因子 \(\beta^{-1/2}\)，方向可任意旋转。

时间键块的 \(Q^{-1}\) 范数至多 \(C r^2\)，由任一空间横轴的零端点 Poincaré 得到，与 \(\tau\) 无关。由 (32) 和每边两个端点的计数，该部分积分后至多
\(C r^2\beta^{-.038}D/b\le C\beta^{-.036}D\)。

空间边块的 \(Q\) 是时间 Dirichlet Laplace 加 \(A_{Bl}\)，没有交叉项。由 [GEOMETRY (7)](GEOMETRY.md) 的热核证明，对任一活跃时间段 \(J\)，二次型不超过
\[
   \frac1{2\beta}\langle g_{Bl,J},A_{Bl}^{-1/2}g_{Bl,J}\rangle,
   \qquad (g_{Bl,J})_e=\sum_{i\in\operatorname{int}J}|\nabla_{i,e}F| .
\]
\(A_{Bl}\) 沿边方向取格 Neumann，另两轴是 Dirichlet。它的热核和逆半幂核逐项非负。因 \(g_{Bl,J}\) 也逐项非负，对同一空间盒的所有活跃时间段求和可用 \(\sum_J g_{Bl,J}=g_{Bl}^\circ\) 的单个二次型上控。这里先对整个 \(F\) 求了各层导数，才按时间段分开，未将分段平均各自平方再按段数平均。这证明 (30)。

## 4　直接放回整空间格的半阶负范数

令 \(A_*=-\Delta_{\rm per}+r^{-2}I\) 为全三维周期格上的标量格 Laplace 加正项，按切口和边方向复制，取 \(L\ge 10r\)。即使局部边方向是 Neumann，也有
\[
     \sum_{B,l}\langle g_{Bl}^\circ,A_{Bl}^{-1/2}g_{Bl}^\circ\rangle
                \le C\langle g,A_*^{-1/2}g\rangle .                \tag{33}
\]
这个式子保留高频权重，最小频率的权上限为 \(r\)。

证明。对每个 \(\lambda\ge0\) 先证相同的结论，逆半幂换成 \((A+\lambda)^{-1}\)。取非负解 \(v_B=(A_{Bl}+\lambda)^{-1}g_{Bl}^\circ\)，暂略方向和切口。沿横轴延零。在边方向上把 \(r\) 条边的值向两侧镜像各延拓 \(r\) 个位置，再乘一段在原区间等于一、向两侧按斜率至多 \(C/r\) 降到零的截断。记此非负延拓为 \(\widetilde v_B\)。在两个端点采用端值重复的偶反射，故边方向上没有额外跳变。于是
\[
 \langle\widetilde v_B,(A_*+\lambda)\widetilde v_B\rangle
     \le C\{\langle v_B,(A_{Bl}+\lambda)v_B\rangle+r^{-2}\|v_B\|^2\}
     \le C'\langle v_B,(A_{Bl}+\lambda)v_B\rangle .
\]
最后用任一横轴的格 Poincaré。各空间盒同尺寸，延拓的邻域重叠次数有共同上界。故 \(v=\sum_B\widetilde v_B\) 的全空间能量至多 \(C\) 倍各局部能量之和。另一方面，\(g\ge0\)，
\[
    \langle g,v\rangle
       \ge \sum_B\langle g_{Bl}^\circ,v_B\rangle
       =\sum_B\langle v_B,(A_{Bl}+\lambda)v_B\rangle .
\]
在 \(A_*+\lambda\) 的内积中用 Cauchy 得所需的逆矩阵不等式。对 \(\lambda\) 以 \(d\lambda/(\pi\sqrt\lambda)\) 积分，逐本征值用
\(\int_0^\infty d\lambda/(\pi\sqrt\lambda(x+\lambda))=1/\sqrt x\)，证得 (33)。这里用到了列导数先取模的非负性。对有符号的逐列和不能原样沿用。

## 5　哪些列时间被保留

取 \(b=\lceil\beta\rceil\)，三个空间轴的区间表各自随机作一次均匀周期平移，平移也记录在 \(\mathscr F\) 中。把 \(g^\circ\) 在未被选入的空间边上延零。若逐层还有
\(\beta^{-1}\sum_e p_{j,e}^2\le M^2\) 的点态上界，则对任何预定 \(p>0\)，
\[
 \frac1{4\beta} E\|g-g^\circ\|_2^2
 \le C_p\left\{\frac1r+\frac rL+\frac1\tau+\frac\tau b
                     +\tau(r+1)^3\beta^{-.9}+\beta^{-.04}\right\}D
                   + M^2 o_R(a^p).                                 \tag{34}
\]
常数随固定物理周期的约定同 [TUBES](../coherent-tube/TUBES.md)。该式同样上控有符号合并的梯度在删除前后的平方差。

证明。任一空间边未进入动态列的概率至多 \(C(1/r+r/L)\)。这是端点层的相对大小和剩余区间长度界，平移独立于原配置。其余每列冻结的时间端点及最末未完成段最多占 \(C(1/\tau+\tau/b)\)。还要处理完整的时间盒。对每个空间盒和切口，把所有完整时间盒纳入一根长 \(b\) 的管。[TUBES (1)–(2)](../coherent-tube/TUBES.md) 给出一个除去 \(o_R(a^p)\) 的共同事件，在其上每根管的总作用不超过 \(C_p b(r+1)^3/\beta\)。同一面至多落入两段，因此达不到 [WILSON (17)](WILSON.md) 的段数不超过 \(2C_p b(r+1)^3\beta^{-.9}\)。这些段删去的时间比例至多 \(C_p\tau(r+1)^3\beta^{-.9}\)。在共同事件外直接用 (29) 的点态版本与 \(M^2\) 上界。

对每列，已知删去时间比例 \(\phi\) 时，所删和的平方至多 \(C b\phi\) 乘全列的逐层平方和。用 (29) 得 (34) 中相应各项。最后给定原配置，对于达到 (17) 的盒，辅助选择仍拒绝的概率至多 \(C\beta^{-.04}\)。先用 \(C b\) 乘被拒绝的逐层平方和，再对辅助选择取期望，同样由 (29) 得最后一项。各项合并不需要不同层的原梯度独立。

例如 \(r=\lfloor\beta^{1/2000}\rfloor,\ \tau=\lfloor\beta^{1/1000}\rfloor\) 时 (34) 的乘数趋零。若只比较已经固定的空间动态列在时间选择前后的差，前两项可去掉，剩余系数即使乘上核的范数 \(C r\) 仍趋零。全空间列的删除界 (34) 本身是无权二范数的，未把前两项也误乘一个发散的 \(r\) 后声称收敛。

## 6　未控制的部分

(30)、(33) 的左边是给定冻结信息的条件方差期望。若跨时段的慢变量已经可以由冻结空间片读取，它在这个左边上不收费。特别地，共享的时间边界是完整空间片时，接近那张片上读数的 \(F\) 本身就能有很小的条件方差。(34) 排除了无权合并梯度都来自罕见坏层的情形，并没有把条件均值的方差交换成这些梯度。需要额外估计 \(\operatorname{Var}(E[F\mid\mathscr F])\)，或建立能控制那些边界变量的其他更新。这是从局部不等式走到整空间长波下界时的限制。
