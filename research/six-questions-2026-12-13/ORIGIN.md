# 第 86 轮三向位移，哪些原点信息可以直接忘掉

## 1　原量词与同一相

核对 [BALANCE (59)–(63)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/BALANCE.md)、[CUBE (16)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/CUBE.md) 与 [CUBIC §2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-dimension86/CUBIC.md)。令 $t\sim C_0\log R$。给定 $R,t$，始终使用同一普通全迹、同裸参数、同一空间和时间长度。三根空间周期可同时微调到合法的格点倍数，在每个固定 $R$ 先按原提取细化。设
$$
 M=(R/t)^{1/4},\quad 2\le b_i\le M,\quad q_0=1,\quad
 q_i=\prod_{k=1}^i b_k,\quad q=q_3,\quad B=M^{12}/q^4=R^{o(1)} .
$$
各 $b_i$ 为整数，不要求互素。取 $\theta_i=u_i/q_i$，只需 $\gcd(u_i,b_i)=1$。按顺序改时间轴时，前 $i-1$ 轴的分母最小公倍数恰为 $q_{i-1}$。所以第 $i$ 次的阶为 $b_i$。前面轴产生的剩余缝，在该步普通正迹取上端时丢掉。每次都处理真空间商和全部 Gauss 约束。最终新周期为 $qt,R/b_1,R/b_2,R/b_3$，后面三者均至少 $qt$，总四体积不变。

记 $G_j$ 如主稿，在 $s=\log t$ 重置初值。将 $G_1(s+h)\le e^{2h}G_1(s)$ 先代入 $G'_2\le4G_1$，再代入 $G'_3\le-2G_3+6G_2$，最后 $G'_4\le4G_3$。源项前因子分别至多 $2,3,6$ 乘 $e^{2h}$，初值项至多 $O(t^2(1+h))$。取 $h=\log q$，因此扭迹对数至多
$$
              B\,[6q^2 G_1(s)+C t^2(1+\log q)] .
$$
同表普通量 $U\ge B q^4G_1(s)$。共同减去的四维压强在比值中消去。这重得
$$
 (1-6/q^2)J_R(t)\le -\log f_\theta+C B t^2(1+\log q),
 \qquad f_\theta=\operatorname{Aff}(\mu,U_\theta\mu).                   \tag{O1}
$$
$\mu$ 是同一普通热圆两张对径完整片的联合律。$U_\theta$ 只平移第二张片。端点的这一读法由[开根平方](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/AFFINITY.md)得到。每个固定 $R$ 角度集合有限，先取得共同子列才可比较。同一原运行一旦有**一**支撑相的低能窗 $(0,g)$ 非空，[第 83 轮整窗输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)迫使普通 $J_R(t)\ge c_g R^3e^{-gt}$。故 (O1) 在同一张普通表上对该族全部角度给上端。没有将三个方向各自选到的相拼成一个相。给定角度上的成功只需沿无界大盒的任意深细化出现。

## 2　合并真实端片的相对位置

设 $\Gamma=\prod_i\mathbb Z/q_i$，其中 $v=(v_i)$ 表位移 $(v_i/q_i)$。对 $b$ 记 $d(b)$ 为全部不同素因子之积。取
$$
 H=\prod_i d(b_i)\,\mathbb Z/q_i,\qquad N=|H|=\prod_i q_i/d(b_i),
 \quad u=(1,1,1) .
$$
也可取其他各自合格的分子 $u$。$u+H$ 的**每一个**成员都合格，且 $N\le M^6$。这是 $\Gamma$ 中满足整陪集都合格的最大子群。因为任一子群投影到坐标的每个素因子 $p\mid b_i$ 时，若非零，就覆盖 $\mathbb Z/p$ 全体，陪集中会有一项在此处被 $p$ 整除。三个素因子积的条件也充分。

给第一端，第二端只给其在 $H$ 下的轨道，保留同一片上全部内部信息。令
$$
 \mu_H=N^{-1}\sum_{h\in H}U_h\mu,\quad
 F_H(u)=\operatorname{Aff}(\mu_H,U_u\mu_H).
$$
此即两种原端片律在轨道商上的亲和度。给定轨道再按均匀群元重抽代表，条件核对两律相同，稳定子不会造成偏差。也可将两片各自独立取 $H$ 轨道，因为同时平移不改变 $\mu$。有以下**双向**控制
$$
 \boxed{\quad\max_{k\in u+H} f_k\ \le\ F_H(u)\
              \le\sum_{k\in u+H} f_k\le N\max_{k\in u+H} f_k .\quad}   \tag{O2}
$$
左边对每个 $k$ 用共同群平均的资料处理。右边写出同一底测度上的密度。把两个和之积开根，以各对项开根之和上控。积分后每个差 $k$ 重复 $N$ 次，恰约去归一。一般只在读取平方根**之前**平均。

因此在 $B=R^{o(1)}$ 下有新的同相充分条件
$$
   -\log F_H(u)\le R^{3-\gamma+o(1)}
        \quad\Longrightarrow\quad \Delta_\xi\ge\gamma/C_0
                   \quad (0<\gamma\le3) .                              \tag{O3}
$$
只给固定逆多项式下端时可取 $\gamma=3$。精确方向是
$-\log F_H(u)\le\min_{k\in u+H}(-\log f_k)\le-\log F_H(u)+\log N$。即使单一指定方向未测到，也可从商上保留的值选出合格平移。若只得到任意更粗的类似度，一般不能代入。

例如 $b_1=b_2=b_3=m$。若 $m$ 为素数，可合并 $m^3$ 个不同相对原点；若 $m=2^v$，可合并 $m^6/8$ 个，在原平移网格上只区分坐标的三个奇偶位。保留的是整个端片的轨道，**没有**把端片内容压成三个比特。奇偶例在固定盒可取 $m$ 为不超过 $M$ 的最大二幂，故 $B$ 有界。若要在 [REPLAY](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/REPLAY.md) 的特定粗时钟上读取，须按主稿从实际因子中选 $b_i$，不能要求它们都是二幂。

## 3　仍只收一份恢复误差

用 $\mu_j$ 表示第 $j$ 层两条真实带。第一种布局随机施行 $h\in H$，第二种施行 $u+h$，隐去 $h$，先验各半。令 $L_j=E\operatorname{Var}(\sigma\mid\text{两条带的报告})$，号 $\sigma=\pm1$。在原端片上同样定义 $L$。若恢复核可按整个 $\Gamma$ 同时协变，恢复的 $\mu$ 与真 $\mu$ 间的 $L^2$ 平方根距离为 $\epsilon_j$，则
$$
    \max_{k\in u+H} f_k
         \ge \frac{[\sqrt{L_j}-2\epsilon_j]_+^2}{N}.                    \tag{O4}
$$
两边布局用相同的恢复核。给出隐藏群元，联合根距离平方就是各群元根距离平方的平均，均至多 $\epsilon_j^2$。再隐去群元不会增大距离。按 [REPLAY (35)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/REPLAY.md) 对最优的有界判别读数用三角不等式，得到 $\sqrt L\ge\sqrt{L_j}-2\epsilon_j$，再用 $L\le F_H(u)$ 和 (O2)。因而若 $L_j\ge R^{-a_0}$，取 $K>a_0/2,\ \epsilon_j\le R^{-K}$ 已够，不需随 $|H|$ 增加 $K$。只要误差代价在报告层支付一次即可。

若还希望不选单位分子，可将所有合格轨道的先验混入第二布局。设 $J$ 个陪集，均匀时 $\widehat F$ 介于它们的平均与平均乘 $\sqrt J$ 之间，直接用开根的凹性和次可加性。故 (O4) 的 $N$ 至多改为 $N\sqrt J$。给号后，内部角标签和两臂都要按相应真条件布局抽取。训练了一个错误率高的分类器不能认证 $L_j$ 的下端。可使用 [AFFINITY (31)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/AFFINITY.md) 的两份子路径，但不许让旧根的隐藏位在给定报告后成为公开信息。

## 4　合数时的精确相消

对任意整数动量向量 $p$，令
$$
 T_i(p_i)=\mathbf1_{q_{i-1}\mid p_i}
             \frac{c_{b_i}(p_i/q_{i-1})}{\varphi(b_i)},\qquad
 c_b(n)=\sum_{d\mid\gcd(b,n)}d\,\mu_{\rm Mob}(b/d).
$$
这里 $\mu_{\rm Mob}$ 是 Möbius 函数。将 $u_i$ 在 $0,\dots,q_i-1$ 内且与 $b_i$ 互素的分子上均匀且独立选出。先对同一模 $b_i$ 的 $q_{i-1}$ 个提升求和，继而对单位群求和，就得 Ramanujan 和的上式。设 $N_0=\prod_i q_{i-1}\varphi(b_i)$。由所有 $f_k$ 是非负配分比，
$$
 0\le \mathbb E_{\rm heat}\prod_i T_i(p_i)
       =N_0^{-1}\sum_{k\ {\rm 合格}} f_k
       \le\max_{k\ {\rm 合格}} f_k
       \le N_0\,\mathbb E_{\rm heat}\prod_i T_i(p_i).                   \tag{O5}
$$
故这个有符号的单标量也足以在对数损失 $O(\log R)$ 下作双向筛查。各 $T_i$ 的期望不能分开相乘。只在真实同一热秩及平移本征标号下用 (O5)，不把某个模型产生的动量当作原场单次抽样。若 $b_i=2^v$，第 $i$ 项是
$2\mathbf1_{q_i\mid p_i}-\mathbf1_{q_i/2\mid p_i}$。合数有多个素因子时，直接仿照素数只删零分子会错误。

## 5　系数 $N$ 的反向检验

在循环群 $\mathbb Z/q$ 上取阶 $q=m^3,\ m\ge5$ 为素数，$H=m\mathbb Z/q$。有效位移沿 $(1/m,1/m^2,1/m^3)$ 的循环子群。令 $X$ 的坐标由块标签 $k\in1+H$ 及位置 $x\in\mathbb Z/q$ 组成，平移只改位置。取块对角实转移，每一块为
$$
                 C_k=I+\tau(U_k+U_{-k}),\qquad0<\tau<1/2.
$$
所有特征值严格正，核逐元非负。用整个矩阵逐元平方后以 Hilbert–Schmidt 范数平方归一得到两片联合表。对任何一个 $a\in1+H$，只有块 $k=a$ 参与，故
$$
 f_a=\frac{2\tau}{|H|(1+2\tau^2)},\qquad
 F_H(1)=\frac{2\tau}{1+2\tau^2}.
$$
因此在一般平移正转移上 (O2) 的系数不能变小。加任意小的正全一矩阵可得到逐元严格正的核并任意逼近该比值。三轴时也可直接取 $\Gamma$ 与第 2 节的 $H$，只要 $u+H$ 与 $0,-u,2u,-2u$ 的余类不交，同样按各 $k$ 置块就得到等式。例子没有四维 Wilson 作用。

运行 **python3 -B origin.py**。程序用精确整数检验所有小分母的合格陪集和 Fourier 权，用有理核直接检查上例及小的正扰动，并给出一张隐藏原点的两臂对照。没有测得实际 $L_j$。本节只检验第 86 轮的换基、相和读取顺序，未替代第 83、84 轮原作用的解析步骤。
