# 接缝原边不能逐根省掉

以下是 [RANK (22)–(26)](../physical-tensor103/RANK.md) 与 [WARD (40)](../physical-tensor103/WARD.md) 的加强。取紧连通正维群、固定忠实表示、两条缝全坐标同时报告，沿 [CENTER (35)](../physical-tensor103/CENTER.md) 的尺寸条件。\(H\) 为事前选定的一组未钉原边的**真实坐标**。记 \(\mathcal E\) 为单圆隐藏平方，\(Q_s\) 为从 \(H\) 内各边微分产生的整个校正向量的许可输出投影，秩为 \(k_s\)。按上游记号
\[
 m_s=E[W\mid G_s],\quad f_s=E[W\mid H,G_s]-m_s,\quad
 C_s=\operatorname{Cov}(W\mid G_s),\quad
                    \Sigma_s=E[f_s f_s^T\mid G_s].
\]
对 \(H\) 外的散度逐边作固定报告的条件积分分部，即有
\[
         \mathcal E\ \ge\ \int_0^\beta E|(I-Q_s)f_s|^2 ds.        \tag{R1}
\]
这里 \(Q_s\) 可以读取 \(G_s\)，若额外读取未报告的原边就不保证此式。对所有满足相同条件居中规则的校正也成立。

## 1　事前固定的方向要逐根覆盖

写 \(r_\rho=\dim_{\mathbb R}\operatorname{span}\{\rho(g)-\rho(h):g,h\in G\}\)。
将两条缝上的 \(6V\) 根空间正边称作信号位置，每个位置有两根相邻原边。
若其中 \(m\) 个位置各至少有一根原边属于 \(H\)，而 \(Q_s\) 在看到场与报告前选定，则存在只依赖固定参数的 \(\gamma,c>0\)，充分大 \(\beta\) 下
\[
 \boxed{\qquad
   \mathcal E\ \ge\ c\int_0^{\gamma\beta}
              (r_\rho m-k_s)_+\,{ds\over1+s} .\qquad}              \tag{R2}
\]
可以把事前独立抽取的子空间再平均。若 \(\sup_s k_s\le k\) 为整数，\(\mathcal E=O(1)\)，则最终必须 \(k\ge r_\rho m\)，连一维的差额也会留下发散费用。
基本 \(SU(2)\) 时 \(r_\rho=4\)。给一张接缝片时为 \(12V\)，给两缝各一张片时为 \(24V\)。只要有**一根**接缝空间原边始终不被微分，就可取该边为 \(H\) 且 \(k=0\)，余项至少是 \(c'\log(1+\beta)\)。故两缝的 \(12V\) 根相邻原边都必须参与。没有声称每个时刻都要用到全部边。

**证明。** 对固定位置 \(e\)，令 \(x\) 为 \(H\) 读到的一根相邻原边，\(W_e\) 是两边之和。残余顶点规变给 \(x\) 的 Haar 边缘。电面矩给 \(E|W_e-2x|^2\le C/\beta\)。在上述 \(r_\rho\) 维实空间取任一单位 \(\xi\)，置 \(\phi=\langle \xi,W_e\rangle\)。对 \(e\) 起点的整套残余顶点规变生成元 \(\mathcal G_j\)，令 \(A_j\) 为报告空间上的对应反对称矩阵。导数同时作用于缝的两侧及未钉入射边。存在 \(c_0>0\) 使
\[
                    \sum_j E|\mathcal G_j\phi|^2\ge c_0 .
\]
确实，把 \(W_e\) 换成 \(2x\) 之后，一旦上式左端为零，连通性将使 \(\langle\xi,\rho(g)\rangle\) 在 \(G\) 上为常数，违背 \(\xi\) 的选取。取单位球紧性下端，再用 \(\mathcal G_j\phi=\langle\xi,(A_jW)_e\rangle\) 及逐根电面矩扣掉 \(O(\beta^{-1/2})\)。

显式取后验散度
\[
 L=\sum_j\left(\mathcal G_j^2\phi+
             \sqrt s\,\langle G_s,A_jW\rangle\,\mathcal G_j\phi\right).
\]
原作用保持不变，\(E[L\mid G_s]=0\)，且
\[
       E[(\phi-E[\phi\mid G_s])L]=-\sum_j E|\mathcal G_j\phi|^2 .
\]
代回真报告后 \(\langle G_s,A_j W\rangle=\langle N,A_jW\rangle\)。每个 \(A_jW\) 仅涉及该顶点的六个信号位置，故 \(E L^2\le C(1+s)\)，常数无体积因子。由 Cauchy 和 \(2x\) 的估计，
\[
 E|\langle\xi,f_{s,e}\rangle|^2
   = E\operatorname{Var}(\phi\mid G_s)-E\operatorname{Var}(\phi\mid H,G_s)
   \ge {c_1\over1+s}-{C'\over\beta}.
\]
选充分小的固定 \(\gamma>0\)，在所列强度段上至少为 \(c/(1+s)\)。

不同位置的 \(E[f_{s,e} f_{s,e'}^T]\) 为零。原边子集 \(H\) 的坐标逐个作可逆规变，故条件均值等变。不同正边总能找到仅接触其中一根的残余顶点，在此平均后该根群矩阵的均值在任意输入上都等于同一个 Haar 平均，取条件均值之差即为零。两条缝使用独立的残余群。空间周期至少四步足够。于是 \(E f_s f_s^T\) 至少有 \(r_\rho m\) 个本征值大于等于 \(c/(1+s)\)。代回 (R1) 得证。

### 基本 \(SU(2)\) 的显式有限格版本

设 \(\delta\) 是被选各位置 \(E|x-z|^2\) 的共同上端，\(z\) 为另一根原边。可取真实电面矩，或用下方的粗界。有
\[
 \mathcal E\ge {1\over4}\int_0^\beta
 \left[{4-\delta\over1+8s}-\delta\right]_+
                   (4m-k_s)_+\,ds .                             \tag{R2a}
\]
确实，置 \(u=E|W_e|^2=4-E|x-z|^2\)。四元数规变给 \(E\phi^2=u/4\)，
\(\sum_j E|\mathcal G_j\phi|^2=3u/4\)，\(\sum_j\mathcal G_j^2\phi=-3\phi\)。若速度 \(v_j=\mathcal G_j\phi\)，则
\(|\sum_j v_j A_j W|^2\le 24\sum_j v_j^2\)，因每个入射位置只有一次左乘或右乘，模长至多 \(2|v|\)。从而
\(E L^2\le 9u/4+18su\)。上面的 Cauchy 下端为 \(u/[4(1+8s)]\)，而 \(2x\) 的单个投影均方误差至多 \(\delta/4\)，得 (R2a)。当 \(k_s\le k\)、\(\delta=O(1/\beta)\) 时，每个恒定缺额至少收取 \((1/8)\log\beta-O(1)\)。

对 \(n=2bV\) 个四维顶点，\(\beta\ge1\) 时可直接用
\[
                    \delta={100+10\,(\log\beta)/b\over\beta}.
\]
三球弦长的 Haar 密度为 \((2/\pi)r^2\sqrt{1-r^2/4}\)，故半径 \(r\le1\) 的球质量至少 \(r^3/6\)，且
\(\int e^{-\beta|I-g|^2/4}dg\le(4/\sqrt\pi)\beta^{-3/2}<3\beta^{-3/2}\)。
四维生成树外各边限到 \(1/(3\sqrt\beta)\) 球，所有面合付至多 \(16n/3\) 的作用。另一侧只留开时间柱电面，得到
\[
 Z_\beta\ge e^{-16n/3}(162\,\beta^{3/2})^{-(3n+1)},\qquad
 Z_{\beta/2}\le (3\beta^{-3/2})^{3(n-V)} .
\]
对一固定方向的所有 \(n\) 张面用平移和 Jensen，
\(E|x-z|^2\le 4\log(Z_{\beta/2}/Z_\beta)/(\beta n)\)。
代入两式，用 \(n\ge16,\ V\ge3,\ \log162<5.1,\ \log3<1.1\) 即得所列粗界。

**有限反查。** 若 \(b\ge\beta\ge2^{24}\)，可取 \(\delta=101/2^{24}\)，因 \((\log\beta)/\beta\) 在此递减。在 (R2a) 中只取 \(0\le s\le2^{14}\)，方括号为正，每个恒定缺额的损失严格超过
\[
          {4-\delta\over32}\,17\cdot{69\over100}
                      -\delta\,2^{14}/4>7/5 .
\]
用到 \(\log2>69/100\)。故在任一圆漏掉一根接缝原边，取这根为 \(H\)，就有 \(m=1,k_s=0,\ \mathcal E>28/5\)。在 [MATRIX (15)](../physical-tensor103/MATRIX.md) 的任一先验区间，单圆隐藏平方的系数至少 \(1/4\)，所以 \(U_M>7/5\)。这反查的是同时合报和许可微分支撑，没有给 \(J\) 本身的下端。

## 2　读到报告后可以选方向，但秩的缺额不能在不同强度间抵销

若 \(H\) 在 \(a\in\{1,2\}\) 条缝上覆盖每个位置的一根相邻原边，设 \(D_g=\dim G\)。允许 \(Q_s=Q_s(G_s)\)。有
\[
 \boxed{\qquad
  \int_1^\beta E\,(aD_gV-k_s(G_s))_+\,{ds\over s}
                  \le C_G(V+\mathcal E).\qquad}                 \tag{R3}
\]
故 \(\mathcal E=O(1)\) 时，一条缝的对数平均秩下端由 \(D_g V/2\) 的首项加强到 \(D_g V\)。两条缝时首项仍为 \(2D_g V\)，且大秩的盈余不能填另一段的缺额。对任意固定 \(\delta>0\)，低于 \(aD_g V-\delta V\) 的 \((s,G_s)\) 在归一对数时钟上的概率为 \(O_G(1/(\delta\log\beta))\)。

**证明。** 把输出只限在上述 \(a\) 条缝，以下矩阵 \(C,\Sigma,P\) 分别为 \(C_s,\Sigma_s\) 和 Ward 投影 \(P_s\) 的主块。由于各缝规变独立，\(P\) 仍是投影。把 \(Q_s\) 的像投到这些输出坐标上，再取其正交补投影 \(R\)，余维最多 \(k_s\)。原向量到原子空间的距离至少是所取坐标到投影像的距离，故
\[
 \int_1^\beta E\operatorname{tr}(R\Sigma)\,ds\le\mathcal E,\qquad
 \int_1^\beta E\operatorname{tr}(C-\Sigma)\,ds\le C_G V .
\]
第二式是条件协方差分解后逐根用 \(2x\) 估计，注意每根只损失 \(O(1/\beta)\)。[WARD §2](../physical-tensor103/WARD.md) 的低奇异值估计与 (40) 给
\[
 \int_1^\beta E\{a D_gV-\operatorname{tr}P+
              \|sC-P\|_{\rm HS}^2\}\,{ds\over s}\le C_G V .
\]
其中第一项也可从两缝总缺额直接上控。

置 \(T=sC,\ Q=\mathbf1_{[1/2,\infty)}(T)\)。由
\((I-T)(I-Q)P=(I-Q)(P-T)P\) 得
\(\|(I-Q)P\|_{\rm HS}\le2\|P-T\|_{\rm HS}\)。故逐个报告有
\[
 \begin{split}
 (aD_gV-k_s)_+ &\le aD_gV-\operatorname{tr}P+\operatorname{tr}(RP),\\
 \operatorname{tr}(RP)=\|RP\|_{\rm HS}^2
     &\le2\|RQP\|_{\rm HS}^2+2\|(I-Q)P\|_{\rm HS}^2\\
     &\le4\operatorname{tr}(RT)+8\|P-T\|_{\rm HS}^2 .
 \end{split}
\]
最后用 \(Q\preceq2T\)。积分合并即得 (R3)。这里没有把逐点条件协方差直接替换为确定的秩矩阵。

## 3　中心障碍对冻结森林的增量

在 [CENTER (36)](../physical-tensor103/CENTER.md) 中记全部商边为 \(H_0\)，半单连通正规子群为 \(S\)，\(z=\dim Z(\mathfrak g)\)。两条缝各选一张相邻片。在各片事先选任意空间森林，合计 \(f\) 根边，原值记为 \(F\)。仅禁止在这些边微分，其他原边允许全部角向方向。对任意固定正交分块次序，隐藏平方的下确界为
\[
 \boxed{\quad
    2 I(H_0,F;Y_\beta)
       =\{2zV+(D_g-z)f\}\log\beta+O_G(V) .\quad}                 \tag{R4}
\]
误差对森林选择一致。第一等号的投影证明与 (36) 相同，未冻结的各边沿 \(S\) 的弱导数为零，冻结边完全保留。将森林各自补成生成树。给 \(H_0\) 后，树值是独立的相应 \(S\) 陪集 Haar。故给 \(H_0,F\) 后，余下的 \(2(V-1)-f\) 根仍为独立陪集 Haar。用 [CENTER (37)–(38)](../physical-tensor103/CENTER.md) 的逐根估计和试密度，在给 \(H_0\) 后对 \(F\) 取信息下端，得
\(2 I(F;Y_\beta\mid H_0)\ge (D_g-z)f\log\beta-O_G(V)\)。
在给 \(H_0,F\) 后对余下树边取信息下端，从 (35) 的总量中扣除即得反向。两棵树的根所差 \(O_G(\log\beta)\) 吸入 \(O_G(V)\)。

这个首项对 \(f=o(V/\log\beta)\) 时的增量未必有分辨率，(R2) 则能检测仅冻结一根边的损失。若同一片冻结带圈图，剩余树边的条件独立性需另证，未将 (R4) 的证明套到该情形。以上秩都约束微分校正的输出，不限制平移共享的参数个数。
