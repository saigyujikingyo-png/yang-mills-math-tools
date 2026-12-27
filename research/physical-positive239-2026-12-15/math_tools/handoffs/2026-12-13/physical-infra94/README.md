# 第 94 轮　同一十盒可以限制到逐面小，或换成四轴正有限维转移

**结论与缺口。** 在第 83–90 轮所列纸面前提下，固定十月的原紧单群、
原忠实表示、历史和裸格，十盒对数配分差的极限可用一份光滑正定的紧支面权读取。
每张面都满足 \(q\le4b_N^{-1/2+o(1)}\)，裸位移导数仍恰为原总面，
四根轴的单步转移都正半定。另一种选择把每条电边的维数严格压到
\(b_N^{D/2+o(1)}\)，\(D=\dim G\)，并有正权、无负项的有限求和公式。
[COVER](COVER.md) 还能在单连通覆盖群上只用近单位的正定单面权，
得到同一无穷轴压力和十盒判据。
**尚未给真实低温十盒积分所需的上端，未降通用二次幂，未证明共同质量间隙。**

## 1　什么量可以替换

固定 [十月提交 3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。
使用 [PublicWilson](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean)
的同一场和 [Wilson/Law](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean)
的未扣真空归一 Haar 积分。\(q(g)=\|\rho(g)-I\|_{\rm HS}/\sqrt{\dim\rho}\)，
面价 \(s(g)=q(g)^2/2\)，总面 \(S=\sum_P s(U_P)\)。
令
\[
 b_N=\bar\beta+c_G\log d_N,\quad
 M_N=\exp((\log\log b_N)^2),\quad t_N=M_N/\sqrt{b_N},\qquad
 \beta=B^0_{N,p}+s .
\]
\(d_N\) 是原每物理长度的格步数，\(p\) 是原方盒索引，\(s\) 是实裸位移。
本页的 \(b_N\) 与第 93 轮的物理压力函数 \(b(x)\) 不同。

固定 \(p\)，所有矩形的物理边长取同一正紧集中的值，格步用四的倍数。
对下表前三类的每种选择，十盒及全部其它固定矩形共用同一面权。则
\[
       \frac{\log (Z_T^{\rm new}/Z_T)}{\mathcal V_T}
              -\frac{\log (Z_{T'}^{\rm new}/Z_{T'})}{\mathcal V_{T'}}
                             \longrightarrow 0                             \tag{I}
\]
在固定 \(s\) 紧段一致。这里 \(\mathcal V\) 是实际物理四体积。
原方盒足够大后只需缩短各轴，任意固定形状的延长论证见
[HARD 第 5 节](HARD.md)。先 \(N\to\infty\) 再 \(p\to\infty\)。
令 \(n,7n,49n\) 各出现 \(i,j,k\) 次，\(i+j+k=4\)，
\(m_{ijk}\) 如 [第 93 轮 RAW](../physical-cold93/RAW.md)。由体积消去，
\[
     a^{\rm new}-a\longrightarrow0,\qquad
         a=\frac1{1296}\sum m_{ijk}\log Z_{ijk},\qquad
         \int_I w(s)\partial_s(a^{\rm new}-a)\,ds\longrightarrow0            \tag{II}
\]
对固定区间 \(I\) 和 \(C^1\) 权 \(w\) 成立，积分式对可微选择用分部积分。
(I) 没有估计单只盒的对数误差，(II) 没有断言逐点导数收敛。

| 可用模型 | 保持的性质 | 导数读法 |
|---|---|---|
| [HARD](HARD.md)、[BARRIER](BARRIER.md)、[WARD](WARD.md) | 可只留 \(q\le t_N\) 的硬壁，或用光滑壁使 \(q\le2t_N\)。取逆对称，过站点平面反射正性 | 截断与 \(s\) 无关时读原总面。硬壁另有边界通量 |
| [COMPACT](COMPACT.md)、[MOMENTS](MOMENTS.md) | 光滑，\(q\le4t_N\)，四轴单步正定核。后者还能使单位处前 \(\asymp M_N^2\) 阶导数精确相同，这是正确量级 | 直接读原总面。局部各固定阶 Ward 余量 \(b_N^C e^{-cM_N^2}\) |
| [FINITE 第 1–6 节](FINITE.md) | 正多项式面权，Gauss 投影，四轴正转移。单边秩和求积节点数 \(b_N^{D/2+o(1)}\) | 微分实际多项式权 |
| [FINITE 第 7 节](FINITE.md) | 单盒对数和任意预定有限阶导数的绝对误差 \(O(n^{-A})\)。无需 (I) 的上游，单边节点数 \(O(b_N^D)\) | 微分偶阶 Taylor 权 |
| [CUT](CUT.md)、[LOCAL](LOCAL.md) | 单盒同样的绝对误差。任一半径 \(b^\delta\) 小盒总能量 \(\le2b^{-\kappa}\)，任意 \(\delta<1/4\)。无须十月层间证法 | 读 \(S-\sum_x\partial_\beta W_x\)，要留局部修正 |

### 传向原冷端

直接改边长，在每个固定 \(x=\log(u/u_0)\) 用 \(s=0\)，(II) 给
[BOXES](../physical-cold93/BOXES.md) 的同一 \(\mathcal A(x)\)。
另采用 [真实尺度律 R1](../physical-renorm91/SCALING.md) 时，
固定十盒边数，\(a(s)\to\mathcal A(-s/c_G)\)。
例如取 MOMENTS 的模型，在原限序中有
\[
    \lim_{N,p}\int_{-R}^0(-s)
       \left[-\frac1{1296}\sum m_{ijk}\,
                            \mathbf E_{ijk,w_s}S\right]ds=V(R)              \tag{III}
\]
对每个固定 \(R>0\) 成立。故 [RAW (G1)–(G4)](../physical-cold93/RAW.md)
可直接用上表相应模型检验。
[BOXES (X3)](../physical-cold93/BOXES.md) 所需的
\[
       \liminf_{X\to\infty}\frac1{\log X}\int_0^X\mathcal A(x)\,dx<\log7
\]
仍然是未验输入。要只得 \(b(x)=o(u^2)\)，可在一列
\(R\to\infty\) 证明 \(V_-(R)=o(R e^{2R/c_G})\)，
\(V_-=\max(-V,0)\)。两项都须先取完前述固定参数的极限。

## 2　(I) 的证明路线和前提

1. [HARD 第 2 节](HARD.md) 用原库存精确覆盖。
   每个带旗站点加相同代价，强制活动仍可放在相同的队伍中。
   由 [第 89 轮 RESTART](../physical-real89/RESTART.md) 的收缩，
   原方盒上每个足够高的固定粗层都有相同的归一化极限。
   这一步不能比较真空标量。
2. [HARD 第 3–5 节](HARD.md) 用联合站点比特保过站点的反射正性。
   转移可能有负根，在两处插入符号算子，在截弧处只取偶步。
   核对 [第 83 轮局部输入](../../2026-12-12/physical-rg83/INPUT.md)、
   [第 84 轮矩形](../../2026-12-12/physical-axis84/RECTANGLE.md)、
   [全层审查](../../2026-12-12/physical-audit84/ALL.md)、
   [第 89 轮 PLANES](../physical-real89/PLANES.md) 与
   [WINDOW](../physical-real89/WINDOW.md) 的修改处。
   位移使用 [第 90 轮 OFFSET](../physical-infra90/OFFSET.md)。
   这些都是本册采用的上游纸面结论。没有把改过的启动当作新获选历史。
3. [BARRIER](BARRIER.md) 直接核对原启动的库存邻域，
   可以逐面减重，省去站点比特。
   [JET](JET.md) 再由常数截面的原预算推出
   \(\max({\rm order}_N,{\rm power}_N)=O((\log b_N)^{1/3})\)。
   在无旗面填入原正则空槽，触旗面以强制活动支付。
   每张超阈面须计满所有带符号方向，才可允许远处只有
   \(\beta t_N q/8\) 的线性代价。
   近处可用解析势匹配至四阶。未证明可以直接删去 Wilson 的四次项。
4. [MOMENTS](MOMENTS.md) 在截断矩阵高斯的自相关中调整有限个 Hermite 系数，
   保留非负性并严格匹配高阶导数。[FINITE](FINITE.md) 则用不同弦长的
   Gegenbauer 正截断平方相乘。Poisson 核的下端证明线性尾需要
   \(\gtrsim \beta t_N\log(1/t_N)\) 次，给出的次数同阶。
   逐边有限求积无须节点构成有限群，原 Gauss 迹保留。

## 3　独立的有限格结果

* [FOURIER](FOURIER.md) 对固定原表示的所有不可约型同时证明
  \(r_\pi(\beta)=\widehat{e^{-\beta s}}(\pi)/z_\beta\) 在高裸强度后递增，
  并压住此前全部强度。低型用热核余项减去常数，
  高型用环境矩阵空间的高斯 Fourier 变换和 Casimir 下端。
* [DELETION](DELETION.md) 以四轴 Schatten Hölder 给
  \(\mathbf E_\beta e^{\sum_P\theta_P s_P}\le\prod_P z_{\beta-\theta_P}/z_\beta\)
  对所有 \(0\le\theta_P\le\beta\) 同时成立，\(\beta\) 足够大。
  整张面删去的版本对任意 \(\beta>0\) 成立。
  同一电层有保留 Gauss 的联合正谱律，(11) 是十盒总面的精确正谱改写。
  不同盒的系数仍有正负。
* [MARGINAL 第 1–4 节](MARGINAL.md) 给正定律一层及隔层任意面集的联合支配，
  每个非负中心插入只付独立单面积分乘一个固定常数。
  **该文第 5 节是未完成的镜像尝试，不作结论使用。**
  镜像时间步会相邻。非正定的硬壁、光滑壁请用
  [FOREST](FOREST.md) 的独立森林证明，保留整次壳厚度，另用
  \(\log\beta=O(V)\)。[FLAGS](FLAGS.md) 证明任意面集上的 Haar 森林下端。
* [WARD](WARD.md) 分开硬边通量和光滑壁的有限阶微分。
  原 Wilson 下所有面都小的事件概率至多为
  \(\exp[-d_N^{4-o(1)}]\)，所以 (I) 不能由并集界得到。
  [CURVE](CURVE.md) 给水平 Wilson Hessian 的低端个数上端
  \(C[V(\ell+n^{-2})^2+\sum q_P^2]\)。
  即使全体面 \(q_P\le t/2\)，仍可有 \(\gtrsim Vt^2\) 个水平根 \(\le-ct\)。
  这排除了逐构型整体凸性，尚未估计这些构型的概率。
  [CHAIN](CHAIN.md) 在基本 \(SU(2)\) 的未知边共面图为森林时，
  用四元数坐标证明直径 \(c/t\) 的条件块对数 Sobolev 估计。
  这不控制多批更新的整体松弛率。
* [FILL](FILL.md) 用皮上平均平行运输和径向逐层填充，
  [CUT](CUT.md) 用自适应包围盒和局部配分比作精确修正。
* [COVER](COVER.md) 在 JET 的允许范围内给近单位中心提升补一个固定正定因子。
  用四次单轴酉扭转和中心删面比较，在有限格去掉分支绕圈和覆盖群二周期。
  两侧常数与格点数和形状无关。
  [LIFT](LIFT.md) 另采用
  [第 86 轮 COMBINED](../physical-confinement86/COMBINED.md)，
  将辅助零周期正谱写成单连通覆盖群的局部正积分。
  它有同一无穷轴压力，但不主张与原配分逐形状相等。
* [PROFILE](PROFILE.md) 在固定李代数内积和固定时钟斜率、
  **变化的有限分支与表示**中给十盒多次换号，
  甚至能在任意指定有限组裸窗口点分别预设导数符号。
  [CONNECTED](CONNECTED.md) 使用连通 \(SU(q)\) 达到任意高的有限强度，
  没有固定同一斜率窗口。二者均不能反驳固定群、固定表示的原历史结论。

## 4　复算和最先复核处

在项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-13/physical-infra94/check.py
~~~

只用 Python 标准库，仅读本目录，不写文件。
[原始输出](CHECKS.txt) 包括十盒权重和折点、全部 \(K_4\) 子图、
两只有限环面的私有边与森林、启动计数、球谐递推、Hermite 正交、
\(S_3\) 单环 Gauss 取迹和九组有理四元数。
这些检查覆盖有限代数与计数，不能认证原层间收缩、实热表或冷端上端。
未作 Lean 形式化。

优先复核 [JET 第 3 节](JET.md) 触旗小面也要补价、
[HARD 第 4–5 节](HARD.md) 的符号插入和粗带到矩形传递、
[MOMENTS 第 3–4 节](MOMENTS.md) 的高阶常数。
[COMPACT 第 2 节](COMPACT.md) 的局部 Hessian 标量临时也记成了 \(d_N\)，
只在该段指二阶校准量，MOMENTS 免去这一校准。
后续要估 (III) 时必须控制长程的跨形状差。
即使局部误差是 \(e^{-c M_N^2}\)，乘 \(d_N^4\) 仍可能发散。
