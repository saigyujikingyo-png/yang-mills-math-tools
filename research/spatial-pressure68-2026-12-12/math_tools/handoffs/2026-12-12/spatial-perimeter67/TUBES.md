# 在真实横向盒中同时旋转平行边

保留 [COST](COST.md) 的原圆。选长方向 \(i\)，把每根 \(i\) 边按其起点的 \(i\) 坐标称为同一层或不同层。**给定所有非 \(i\) 边后，各层的 \(i\) 边组条件独立**，因一个面最多只含同一层上的两根 \(i\) 边。允许再固定各层中指定盒外的其余 \(i\) 边。

## 1　有限盒的上端

横向三维盒 \(D=[-H,H]^3\)，\(H\) 暂时固定。令 \(h_z\) 为这个盒中横向位置 \(z\) 的 \(i\) 边。将每层起始侧横向边沿固定树平行搬运至共同标架，另一侧的框架可以不变。在这个标架中以 \(U_{xy}\) 表示起始侧从 \(x\) 到 \(y\) 的横向边。取
\[
       \eta_D=\sum_{p\subset D}\|\rho(U_p)-I\|.
\]
盒内每个 \(U_{xy}\) 距单位阵至多 \(C_H\eta_D\)，由树圈填面得到。这里只读起始侧。与盒外相连的边无需这个估计。

令 \(A_z=a_z E\in\mathfrak g\) 为沿同一单位李方向的确定阵列，盒外取零，按 \(h_z\mapsto e^{tA_z}h_z\) 变换。条件密度 \(p\) 的对应方向导数记为 \(D_A\)。Haar 分部积分与真实作用给
\[
 E_p |D_A\log p|^2=-E_p D_A^2\log p
   \ \le\ \beta\left(\sum_{x\sim y}|A_x-A_y|^2+
                          C_H\eta_D\sum_{x\in D}|A_x|^2\right).       \tag{12}
\]
每根无向边只计一次，含连到盒外的边。确实，面迹可写成归一实迹
\(\mathrm{tr}(e^{-tA_y}U_{yx}e^{tA_x}V)\)，其中 \(V\) 酉，矩阵指数在 \(\rho\) 中取。若 \(U_{yx}=I\)，二阶乘子是
\(A_y^2+A_x^2-2A_y A_x=(A_x-A_y)^2+[A_x,A_y]\)。
**逐方向时这最后的对易子不能直接删去。** 为免付它，取标量函数 \(a\) 和任一单位李代数元 \(E\)，只用 \(A_x=a_x E\)。两指数此时对易，负二阶实迹上端是 \((a_x-a_y)^2\)，误差至多 \(C_H\eta_D(a_x^2+a_y^2)\)。一端在盒外时只有一个指数，对任意 \(U_{yx}\) 有同一上端。

现在把 \(A\) 放宽为任意李代数阵列。若 \(A_x,A_y\) 不共线，保留额外项
\[
   C_H\zeta_D\sum_x|A_x|^2,\qquad
   \zeta_D=E_p\sum_{\substack{p'\ {\rm 含}\ i\\
                          \text{两根 }i\text{ 边均在 }D}}
                      \|\rho(U_{p'})-I\| .                          \tag{13}
\]
这是因为 \(\operatorname{tr}[A_x,A_y]=0\)，实际面距也控制 \(V-I\) 到 \(O_H(\eta_D)\) 误差。故 (12) 原式只在共线测试时使用，一般方向以 \(\eta_D+\zeta_D\) 代替 \(\eta_D\)。两个相距有限的目标将用到 (13)。单一目标另有下面的无附加项证明。

令 \(G_D=(-\Delta_D)^{-1}\) 为三维 Dirichlet 格林核，置 \(F=\pi(h_0)\)。对任意单位向量 \(v\)，\(p\) 下 \(Fv\) 的平方范数为 1。用
\(a_x=G_D(x,0)/G_D(0,0)\)，在这个固定 \(a\) 上同时取全部李方向。任意线性组合仍是共线测试，故得分 Gram 至多
\(\beta(G_D(0,0)^{-1}+C_H\eta_D)I\)。
以中心化的 \(Fv\) 投到得分的线性空间，分部积分给各配对
\(-d\pi(e_l)(E_p F)v\)。于是
\[
 1-\|(E_p F)v\|^2
    \ge \frac{\mathcal C_\pi\|(E_p F)v\|^2}
              {\beta(G_D(0,0)^{-1}+C_H\eta_D)}.
\]
对全部 \(v\) 取上得
\[
 \|E_p\pi(h_0)\|_{\rm op}
    \le\exp\left(-\frac{\mathcal C_\pi G_D(0,0)}{2\beta}
               +\frac{C_H\eta_D}{\beta}+\frac{C_H}{\beta^2}\right).  \tag{14}
\]
对 \(h_0^{-1}\) 取伴随同样成立。改变框架只是在端点乘酉矩阵。

## 2　同时切断一条长边的中部

从 \(i\) 向原长边 \(S\) 中选择 \(l\le u\) 根，每根取同一横向盒，固定该组 \(i\) 边以外的全部原变量为 \(\mathcal O\)。不同层逐一应用 (14) 并用条件独立，得
\[
 \|E[S\mid\mathcal O]\|_{\rm op}
   \le \exp\left(-\frac{l\mathcal C_\pi G_D(0,0)}{2\beta}
       +\frac{C_H}{\beta}\sum_{s=1}^l\eta_{D,s}
       +\frac{C_H l}{\beta^2}\right) .                             \tag{15}
\]
对 \(l\le A\beta\)，用 \(E\eta_{D,s}=O_H(\beta^{-1/2})\) 及指数的有界性可直接平均。特别 \(l/u\to1\) 时，
\[
 E\|E[S\mid\mathcal O]\|^2
 \le \exp(-\mathcal C_\pi G_D(0,0)u/\beta)+o_H(u/\beta).              \tag{16}
\]
两条平行线相隔超过 \(2H+1\) 时同一层选两个盒，它们没有共同作用面。任意端点酉连接段若不触及所选边，在给 \(\mathcal O\) 后可原样保留。于是两线矩阵积的归一实迹期望也有 (16) 的上端。这里先固定 \(H\) 再取原群参数极限，最后 \(H\to\infty\)。

## 3　任意长边的上端

若需处理任意 \(l\)，(15) 中的指数可以按空间片上的真实面收费。把固定 \(H\) 的每个相对位置 \(p\) 单列，其沿 \(i\) 轴在不同起点处的平移集合记为 \(\mathcal P\)。任选一个面方向作为时间，\(\mathcal P\) 位于同一个电层，横向链接各异。逐一删除这个电层中这些边的电权，得
\[
 E\exp\left(\beta\sum_{p\in\mathcal P}(1-\Phi(U_p))\right)
      \le c_\beta^{-|\mathcal P|},\qquad
 c_\beta=\int_G e^{-\beta(1-\Phi(h))}\,dh .                           \tag{17}
\]
证明如下。单边正卷积的平凡型本征值为 \(c_\beta\)，删去该边得到的卷积是投影到常数。正算子序下后者至多为原卷积的 \(c_\beta^{-1}\) 倍。张量积后夹回磁半权和 Gauss 投影，再与同作用转移的正幂取迹，分母正是原圆。格点数有限，无需角色积分逐项非负。若同一相对位置只取部分层，论证不变。

现在 \(c_\beta\ge c(1+\beta)^{-\dim G/2}\) 由单位元小球给出。对任意固定正数 \(D_0\)，Young 不等式及 (17) 给
\[
 \log E\exp\left(\frac{D_0}{\beta}
            \sum_{p\in\mathcal P}\|\rho(U_p)-I\|\right)
 \le C_{D_0}|\mathcal P|\frac{\sqrt{\log(2+\beta)}}{\beta^{3/2}} .
\]
确实在指数中用 \(\lambda\beta(1-\Phi)\) 加常数 \(C_{D_0}/(\lambda\beta^3)\) 控每项，取 \(\lambda=\beta^{-3/2}/\sqrt{\log(2+\beta)}\)，再用凹幂。对盒内有限种位置使用 Hölder，得到 (15) 对任意 \(l\) 的平均算子范数上端
\[
  \exp\left[-\big(\mathcal C_\pi G_D(0,0)-o_H(1)\big)l/(2\beta)\right].
                                                                    \tag{18}
\]
多条边可同时用此估计，只须所选 \(i\) 边组彼此无共面耦合。

## 4　固定横向间隔

两根 \(i\) 边在横向相隔固定 \(x\ne0\)，令 \(D\) 同时包含它们，考察
\(F=\pi(h_0)\otimes\bar\pi(h_x)\)。
在全部 \(A\) 上用 (12)–(13)。写
\(\mathcal G=(-\Delta_D+C_H(\eta_D+\zeta_D)I)^{-1}\)。分部积分和全矩阵投影给
\[
 1-\|(E_p F)v\|^2\ \ge\
    \frac{\mathcal C_\pi}{\beta}
       (\mathcal G_{00}+\mathcal G_{xx}-2\mathcal G_{0x})
                                  \|(E_p F)v\|^2 .                  \tag{19}
\]
两个目标处的李导数列各有平方和 \(\mathcal C_\pi\)，联合项用 Cauchy，\(\mathcal G_{0x}\ge0\)。对固定 \(H\) 换回 \(G_D\) 只差 \(C_H(\eta_D+\zeta_D)\)。\(\zeta_D\) 对 \(i\) 面的期望可先用条件 Jensen 把指数退回原场，随后每个固定位置沿 \(i\) 平移时若其方向含 \(i\)，就取其**另一**面方向为时间，仍在同一电层。(17)–(18) 的估计照用。

在长 \(u\) 的两个平行边间形成闭环，两个短边各取相同的横向路径，给定 \(\mathcal O\) 后均保持。向量化短路径酉矩阵，按 \(\dim\pi\) 的平方根归一，两端都是单位向量。因此 (19) 可沿 \(u\) 层相乘，无维数前因子。结合 (5) 和 (2) 有
\[
 \lim_{\beta,u\to\infty}-\frac{\beta}{u}\log Q_S(u)
         =\mathcal C_\pi[\mathscr G(0)-\mathscr G(x)].              \tag{20}
\]
此处 \(S\) 是 [COST §3](COST.md) 的固定横路，\(u<T_i\)。若 \(u/\beta\) 无界，(5) 的下端先用于 \(\lfloor\beta\rfloor\) 格，再以 (1) 对数凸性外推到 \(u\)，右端则直接用 (19)。盒尺寸在原极限之后才放开。
