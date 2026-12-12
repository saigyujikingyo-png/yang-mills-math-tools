# 在同一原圆内用弱观测和稀疏补报切断一段桥

这里用四维普通 Wilson 作用，\(G\) 固定为正维紧矩阵 Lie 群，取给定忠实酉表示，实正交情形相同。内积为实归一迹，矩阵范数用对应 Hilbert–Schmidt 范数，\(|U|=1\)。格距 \(a\)，边长 \(R/a\) 偶数，\(\beta/\log(1/a)\to c_G>0\)。用 \(s_p=|U_p-I|^2/2\)，每个几何面在作用 \(\beta\sum_p s_p\) 中计一次。所有常数允许依赖群和表示。

本页给出一份可在任意共同物理带使用的报告。只在带内加入独立辅助观测和标记。没有改变原作用、温度、边界或布局。取观测精度 \(t\) 满足
\[
          t/\sqrt\beta\longrightarrow\infty,\qquad t/\beta\longrightarrow0 .
\]
例如 \(t=\sqrt\beta\log(2+\beta)\)。观测的单边噪声尺度 \(1/\sqrt t\) 大于 \(1/\sqrt\beta\)。

## 1　报告的局部规则

在原时间轴取厚度 \(m\ge4\) 个格步的带。带内的边包括 \(0,\ldots,m\) 各层全部空间键和相邻层之间的时间键。带面取全部电面及内层的磁面，边界两张片上的磁面留给外侧。记 \(M=3(R/a)^3\)。

每条带边 \(e\) 观测
\[
                     Y_e=X_e+\xi_e/\sqrt t ,                        \tag{E1}
\]
其中 \(\xi_e\) 是环境实矩阵空间的标准高斯，彼此独立，独立于原场。基本表示 \(SU(2)\) 还可改用三球上的群值观测
\[
           \Pr(Y_e\in dy\mid X_e)=C^{(t)}_1(X_e,y)\,dy
                                 \ \propto\ e^{t X_e\cdot y}dy .    \tag{E2}
\]
\(C^{(t)}\) 是 [ELECTRIC](ELECTRIC.md) 中将参数 \(\beta\) 换成 \(t\) 的核。

取固定小常数 \(\kappa,\rho>0\)，先取 \(\kappa\)，再取 \(\rho\)。令
\[
                          D=\kappa t/\beta,\qquad d^2=\rho D .
\]
对 (E1) 取 \(Y_e\) 在 \(G\) 上的最近点 \(C_e\)，只在固定小管状邻域内使用。管外直接判这条边失败。(E2) 取 \(C_e=Y_e\)。在固定的正交 Lie 基中，若可写成
\[
                     X_e=C_e\exp A_e,\qquad \|A_e\|_\infty<d ,
\]
且在上述管内，记为通过，反之为失败。使用单位元邻域中唯一的小对数。报告每条边的通过位。

对四条边均通过的带面 \(p\)，设 \(H_p(A)=U_p(C\exp A)-I\)，
\(L_p(A)=H_p(0)+H'_p(0)A\)。用非负光滑凸函数 \(\chi_D(L)\)，在 \(|L|\le D\) 为零，且
\[
       (|L|-2D)_+\le\chi_D(L)\le (|L|-D)_+,\qquad
       |\nabla\chi_D|\le1,\qquad 0\preceq\chi_D''\preceq C D^{-1}I .
\]
可将 \((|L|-sD)_+\) 对 \(1<s<2\) 内的光滑概率密度平均。记 \(|A_p|^2=\sum_{e\subset p}|A_e|^2\)。给定真场和读数后，各面独立以概率
\[
                e^{-V_p(A)},\qquad
         V_p(A)=K\beta\,\chi_D(L_p(A))|A_p|^2                     \tag{E3}
\]
标为成功，\(K\) 是下节先确定的大常数。报告成败位，不报告投币种子。已有失败边的面跳过这步。

补报的边为下列并集，称为冻结边。

* 所有失败边。
* 每张含失败边的带面的全部边。
* 每张 (E3) 失败的带面的全部边。

先按原值补报，随后可按第 4 节给出有限格号。其余边称为活动边。报告的所有输出都是局部规则。尤其没有先看某种布局下的远端核再选标记。

**稀疏性。** 每条边冻结的概率至多
\[
                         C e^{-c t^2/\beta} .                       \tag{E4}
\]
这是两布局各自原平衡律的估计。给原场，单边观测在距离 \(c_G' d\) 内肯定通过，尾概率至多 \(C e^{-c t d^2}\)。(E2) 用单位球面体积和 \(1-\cos\theta\asymp\theta^2\) 即可。若四条边通过，则
\(|H_p(A)-L_p(A)|\le C d^2\)。取 \(\rho\) 足够小，(E3) 失败要求 \(|U_p-I|\ge D/2\)。由[真实原面指数矩 (1)](../coherent-tube/TUBES.md)，\(E e^{\beta s_p/2}\le C\)，故概率至多 \(C e^{-c\beta D^2}\)。两指数均为固定常数乘 \(t^2/\beta\)。每边入射面有界，得到 (E4)。这里没有把整带坏事件作并集，也没有在给定端片值后假设原面尾界仍统一。

## 2　给定报告后的确定性曲率界

把 (E1) 或 (E2) 及标记写进原联合密度，再固定报告。对活动边，剩余定义域为每个坐标的开区间 \((-d,d)\) 的乘积。每个含活动边的带面都满足四边通过且标记成功。冻结的相邻边在该面上仍落在各自小方盒内。凡可能引入非光滑拒绝因子 \(1-e^{-V_p}\) 的面，其四条边都已冻结。实际条件密度中，活动边上逐面增加 \(V_p\)，并保留所有原 Wilson 面价。后验仍是原布局的真条件律。

令 \(\Phi(A)\) 为这些带内活动边的负对数密度，含指数坐标的 Haar 因子和观测似然，暂不含两端以外的因子。边界的活动变量也暂作坐标。对全部可能报告和足够细格，
\[
               c t I\preceq \Phi''(A)\preceq C\beta I .             \tag{E5}
\]
矩阵元只在同一边或同一面上非零。接下来的混合导数只用到内部变量及与边界的相互作用。

证明。对一个面写 \(B=L'_p=H'_p(0)\)，测试方向为 \(h\)。群乘积及逆在本图上的前两阶导数有统一上端。利用 \(\|H'_p(A)-B\|\le C d\) 和前述二阶余项，
\[
 \partial_h^2\frac{\beta|H_p(A)|^2}{2}
    \ge \frac{\beta}2 |Bh|^2
                    -C_1\beta (|L_p|+d^2)|h|^2 .
\]
另一方面，\(\chi_D\) 凸，故
\[
 \partial_h^2 V_p
    \ge 2K\beta\chi_D|h|^2-4K\beta |A_p|\,|h|\,|Bh|
    \ge 2K\beta\chi_D|h|^2
                   -\frac{\beta}4|Bh|^2-C_2 K^2\beta d^2|h|^2 .
\]
取 \(2K\ge C_1\)。由 \(|L_p|\le\chi_D+2D\)，合并后下端至少为
\(-C_3\beta(D+d^2)|h|^2\)。上端也至多为 \(C_4\beta|h|^2\)，因为 \(|A_p|^2/D\le C\rho\)。这一步允许 \(|L_p|\) 在邻域中大于 \(D\)。若只在真实点用小面估计而遗漏 (E3)，不能保证整个后验区域上的凸性。

每条边的观测势在该小方盒上 Hessian 至少 \(3tI/4\)，由 (E1) 的 \(t|Y_e-C_e\exp A_e|^2/2\) 在 \(Y_e=C_e,A_e=0\) 处的 Hessian \(tI\) 及统一连续性，取固定管宽充分小即可。(E2) 只差常数。Haar 的负对数 Hessian 有固定上、下端。每边至多六个带面，固定 \(K\) 后选 \(\kappa,\rho\) 足够小即得 (E5)。若只把内部变量作为自由坐标，(E5) 的主子矩阵界仍成立。

## 3　带两端的有限格交比

把左、右片的活动坐标分别记为 \(u,v\)，其余为 \(A_{\rm in}\)。给定同一报告，定义
\[
           W(u,v)=\int e^{-\Phi(u,A_{\rm in},v)}\,dA_{\rm in}.
\]
两端单独的任意正因子不改变以下结论。内域由边上小方盒组成，与 \(u,v\) 无关。若某一端没有活动坐标，下式左端为零。
\[
  \boxed{\quad
     \sup_{u,\widetilde u,v,\widetilde v}
       \left|\log\frac{W(u,v)W(\widetilde u,\widetilde v)}
                       {W(u,\widetilde v)W(\widetilde u,v)}\right|
        \le C M\beta\,\exp[-c(m-2)\sqrt{t/\beta}] .
        \quad}                                                      \tag{E6}
\]

这里给出所需的加权方差论证。把每条空间边赋所在层号，每条时间边赋起点层号。对固定 \(u,v\)，用 \(\mu\) 表内域归一测度，\(\mathscr L=-\Delta+\nabla\Phi\cdot\nabla\) 取 Neumann 边界。对光滑 \(f\) 解
\(\mathscr L h=f-E_\mu f\)。在每个固定有限格，光滑正密度和有界长方体保证均值零子空间的弱解存在。它属于 \(H^2\)，因为 Neumann Laplacian 的右端
\(f-E f-\nabla\Phi\cdot\nabla h\in L^2\)，可用长方体余弦级数验证。对任一坐标 \(i\) 有
\[
 E_\mu[\partial_i f\,\partial_i h]
   = E_\mu\!\left[|\nabla\partial_i h|^2+
                   \sum_j \Phi''_{ij}\partial_i h\,\partial_j h\right].
\]
先用有限余弦和 \(h_n\) 和 \(f_n=\mathscr L h_n\) 计算。法向 \(i\) 的边界上 \(\partial_i h_n=0\)，其余边界上该导数的法向导数为零。左端再分部一次把 \(\partial_i\) 从 \(f_n\) 移开，故 \(H^2\) 极限已够。

若 \(\nabla f\) 只触层号不超过 1 的坐标，令
\(w_i=\exp(\omega(\mathrm{layer}(i)-1)_+)\)，
\(\omega=c_5\sqrt{t/\beta}\)。乘 \(w_i^2\) 后求和。把 Hessian 项对称化，与
\(\langle w\nabla h,\Phi'' w\nabla h\rangle\) 的差含
\((w_i-w_j)^2\Phi''_{ij}/2\)。非零元层差至多一且每行有界个，故差的绝对值至多
\(C\beta\omega^2\|w\nabla h\|^2\)（\(\omega\le1\)）。用 (E5)，固定 \(c_5\) 充分小，可得
\[
    \|w\nabla h\|_{L^2(\mu)}\le (C/t)\|\nabla f\|_{L^2(\mu)} .
\]
若 \(\nabla g\) 只触层号至少 \(m-1\) 的坐标，则
\[
   |\operatorname{Cov}_\mu(f,g)|
      =|E_\mu\langle\nabla h,\nabla g\rangle|
      \le (C/t)e^{-\omega(m-2)}
                         \|\nabla f\|_{L^2}\|\nabla g\|_{L^2}.       \tag{E7}
\]
取 \(f=\partial_{\dot u}\Phi,\ g=\partial_{\dot v}\Phi\)，两梯度的范数至多 \(C\beta|\dot u|,C\beta|\dot v|\)。二者按上面要求局限于两端。没有直接连接两端的面，故 \(\partial_{\dot u}\partial_{\dot v}\log W\) 正是这两函数的协方差。两端各自的坐标直径至多 \(C\sqrt M d\)。沿两条线段积分 (E7)，用 \(d^2=O(t/\beta)\) 得 (E6)。

## 4　只需给冻结边的有限格号

给每个冻结边报告直径至多 \(\eta\in(0,1)\) 的格。对通过边可用其 \(A\) 坐标网格，对失败边可用群上的固定细网格。各格和判定位只依赖于当前观测和上述规则。每根的字母个数至多 \(C\eta^{-C}\)。对几乎处处可行的报告取对应格内代表，通过者选在同一方盒中。

在计算两侧互相作用时，将一切涉及活动边的带面中的冻结坐标换成代表。也把接触带外的作用中出现的边界冻结边换成代表。其余**只读带内冻结边**的因子全部原样保留，包括观测似然、可能为零的拒绝因子和格内支撑约束。它们在这次替换后与活动边和两侧外场完全分离，其联合积分是同一报告的公共常数。替换的每个作用因子的对数变化至多 \(C\beta\eta\)，因为 Wilson 面价光滑，(E3) 在所用坐标图内的一阶导数也为 \(O(\beta)\)。其中遇到活动边的面一定没有失败边。故原未归一密度与替换后的密度比值在
\[
            [e^{-\epsilon_{\rm grid}},e^{\epsilon_{\rm grid}}],
       \qquad \epsilon_{\rm grid}\le C\beta M m\eta                 \tag{E8}
\]
内。该比较不对拒绝概率取对数。替换后 (E5)–(E6) 仍按相同常数成立。若给出原值，取 \(\epsilon_{\rm grid}=0\)。

例如 \(t=\sqrt\beta\log(2+\beta)\)，\(m=O(\beta\sqrt{\beta/t})\)，
\(\eta=a^{p+6}\)（固定 \(p>0\)）。按 (E4)，报告的所有离散补充项，包括逐边、逐面标记，在任一布局下的联合 Shannon 熵至多
\[
              C M m\, (1+\log(1/\eta)+t^2/\beta)e^{-c t^2/\beta}.
                                                                    \tag{E9}
\]
用二元熵界和次可加性即可。该量除以 \(M\) 后比 \(\beta\) 的任意固定负幂都小。连续弱观测 (E1) 或 (E2) 未计入这份补充熵。式 (E9) 本身不能保证补充项对布局的后验信息趋零。
