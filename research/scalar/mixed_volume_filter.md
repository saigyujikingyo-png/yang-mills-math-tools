# 五格 Wilson 标量方环的同构型空间动量滤波

在真实 \(SU(2)\) Wilson 格 \(5^3\times5,\ \beta=2.299188\) 上比较两种切片试函数。四角的两个坐标方向各移一格，方环是一个基本面，早片距参考片 \(b=2\) 格，距奇数时间圆的中点半格。两读数从同一个四维构型和同一有序四角标签取得。每张空间片先作一次 \(\alpha=0.4\) 的同步 APE。测量前固定了两个正式批、所有滤波系数、主要比例和独立留出方式。[预登记](mixed_volume_filter_data/design.md) · [原五格方环定义](mixed_volume_witness.md) · [APE 原文](https://www.sciencedirect.com/science/article/abs/pii/0370269387911609)

固定的低通试函数单独捕获了原方环下界的 \(0.4302\pm0.0619\)，配对双侧 95% 工作区间为 \([0.3061,0.6045]\)。连同原方环一起使用的合档点估为原方环的 \(1.1043\pm0.0326\) 倍。独立留出批对这个额外收益的下端仍容许零。[两批全部结果与同构型协方差](mixed_volume_filter_data/combined.json) · [独立留出结果](mixed_volume_filter_data/batch-b.json)

## 读数与归一

三个空间方环取向的半迹 \(O_j(t,x)\) 分别进行相同的周期空间卷积。按原定义减去各取向逐片的空间均值，再作取向配对及空间平均，四角符号差的 Fourier 乘子为 \((1-e^{ip_x})(1-e^{ip_y})\)，所以其中任一动量分量为零的模式都消失。在响应和参考两片各乘
\[
 F(n)^{1/2}=\exp[-(\widehat p^2(n)-\widehat p_{\min}^2)/2],
 \quad \widehat p^2(n)=4\sum_{i=1}^3\sin^2(\pi n_i/5),
 \quad \widehat p_{\min}^2=2.7639320225 .
\]
双线性配对的总权即 \(F(n)\)。\((1,1,0),(1,1,1),(1,2,0)\) 三支模式的总权依次为 \(1,0.2510844,0.1068779\)。这里 \(m_0a=1\) 是试函数的预设宽度。滤波的支架包含单个有限空间片。三种接缝和所有时间更新都采样完整 Wilson 作用。[三个正接缝的位移归一](https://arxiv.org/pdf/1011.2727#page=2) · [公开的 Wilson 测度源码](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L26-L67)

令原方环和滤波方环分别对应 \(i=r,f\)。每个标签和时间原点先计算 \(H_i=h_i(X_b,z)-h_i(X_{N-b},z)\)，再计算签响应 \(v_i=E[(\sigma_d-\sigma_e)H_i]\)、均方 \(M_i=E[H_i^2]\) 与交叉均方 \(C=E[H_rH_f]\)。每个构型共读普通、轴移或面对角接缝允许的 \(320,160,80\) 个有序放置。三种类别按
\[
 (w_0,w_x,w_{xy})=\frac{(1,2e^A,e^{A+B})}{1+2e^A+e^{A+B}}
\]
加权，\(A,B\) 来自独立的真实五格配分测量。只有轴移类给非零签响应。若 \(q_i=E_x[(\sigma_d-\sigma_e)H_i]\)，则 \(v_i=w_xq_i\)。对单试函数的总体最优变分下界 \(B_i^*=v_i^2/(2M_i)\)，主比较为
\[
 {\cal R}=\frac{B_f^*}{B_r^*}
         =\left(\frac{q_f}{q_r}\right)^2\frac{M_r}{M_f}.
\]
第一因子的配分完全相消，第二因子对三类使用同一配分校准。[五格配分校准与完整协方差](mixed_volume_partition_data/combined.json) · [观测量与正路径代码](mixed_volume_filter.cpp)

## 配对误差和独立留出

两批各有三种接缝，每类六条独立链，3 冷 3 热，每链测量 98304 扫，每四扫同时读两套试函数。总计 3538944 个全格测量扫，884736 个包含全部时间原点的配对观测。同一构型的九个分矩始终分在同一块。每类取整链及 \(256,1024,4096\) 扫分块中对所求梯度方向方差最大的值，再加入独立两配分参数的共同误差。主单侧 95% 下端为 \(\exp[\log\widehat{\cal R}-t_{.95,\nu}s_{\log{\cal R}}]\)。\(\nu\) 取所用三类链与两条归一路径自由度的最小者。这些区间的覆盖率依赖链的混合和对均值的近似，不给出解析误差的保证。[分块、校准和对数比代码](mixed_volume_filter.py)

配分无关的对照采用四个同时 Fieller 集合，分别覆盖轴移类的 \(q_f/q_r\) 以及三个 \(M_{r,c}/M_{f,c}\)。每个集合对候选真比值 \(t\) 用带协方差的线性量 \(\widehat n-t\widehat d\) 反演双侧检验，对四个集合平均分配总误差 \(0.05\)。总体 \(M_r/M_f\) 以 \(w_c M_{f,c}/M_f\) 为正权，落在所有类别比值的上下极值之间。因而由同一组同时集合还可报告 \(\mathcal R\) 的上下两端。必要时保留 Fieller 集合的不连通或无界形状。[Fieller 原文](https://academic.oup.com/jrsssb/article/16/2/175/7026708)

两试函数合用时，令 \(\boldsymbol v=(v_r,v_f)\)，\(K=\left(\begin{smallmatrix}M_r&C\\C&M_f\end{smallmatrix}\right)\)。总体最优值为 \(B_2^*=\boldsymbol v^\top K^{-1}\boldsymbol v/2\)。训练批 A 单独用 \(1:2:1\) 类权固定 \(\eta=(4.27501363,9.91760445)\)。验证批 B 在自己的构型和共同配分权上评估
\[
 L(\eta)=\eta^\top\boldsymbol v-\tfrac12\eta^\top K\eta,\qquad
 B_2^*-B_r^*\ \ge L(\eta)-B_r^* .
\]
同一验证样本的 \(L(\eta)\) 和 \(B_r^*\) 保留协方差。合档的二元拟合值具有数据内优化偏差，留出的固定方向单独报告。[A 批冻结的全部矩阵和系数](mixed_volume_filter_data/frozen-a.json)

看过 A 批后、读取 B 批观测之前，另外固定了一个直接检验二元总体增益的方法。写 \(r=q_f/q_r,\ j=C/M_r,\ s=M_f/M_r\)，则满秩时
\[
 \frac{B_2^*}{B_r^*}-1=\frac{(r-j)^2}{s-j^2}.
\]
若格拉姆矩阵秩一，\(H_f=jH_r\) 几乎处处成立，增益为零。给 \(r\)、三类的 \(j_c=C_c/M_{r,c}\) 及 \(s_c=M_{f,c}/M_{r,c}\) 共七个 Fieller 集合分配总误差 \(0.05\)。总体 \(s,j\) 以 \(w_c M_{r,c}/M_r\) 为共同凸权。若响应区间与所有 \(j_c\) 的区间包络分离，就能给二元总体相对增益一个严格为正的工作下端。B 批独立验证这一补充判别。[留出前补充方案](mixed_volume_filter_data/heldout-plan.md)

## 实测结果

| 正式数据 | \({\cal R}\) 与标准误 | 主单侧 95% 下端 | 主双侧 95% 区间 | 免配分同时区间 |
|---|---:|---:|---:|---:|
| A | \(0.4938\pm0.0948\) | \(0.3354\) | \([0.3015,0.8087]\) | \([0.2275,1.0825]\) |
| B | \(0.3725\pm0.0811\) | \(0.2402\) | \([0.2129,0.6520]\) | \([0.1453,0.8689]\) |
| A 与 B | \(0.4302\pm0.0619\) | \(0.3275\) | \([0.3061,0.6045]\) | \([0.2741,0.6656]\) |

合档给 \(v_r=(54.161\pm3.209)\times10^{-6}\)、\(v_f=(7.121\pm0.457)\times10^{-6}\)。相应均方为 \(M_r=(10.6965\pm0.0112)\times10^{-6}\)、\(M_f=(0.4299\pm0.0005)\times10^{-6}\)，交叉均方为 \(C=(0.7587\pm0.0012)\times10^{-6}\)。低通后的签响应保留约 \(13.1\%\)，均方保留约 \(4.0\%\)，代入响应的平方与均方之比便得到表中结果。两试函数的 \(H\) 归一内积为 \(0.35383\pm0.00044\)，共同构型上两个 \(B_i^*\) 估计的工作相关系数为 \(0.3221\)。[原始九个分矩与同构型误差](mixed_volume_filter_data/combined.json)

两项单独最优下界分别为 \(B_r^*=(137.12\pm16.25)\times10^{-6}\)、\(B_f^*=(58.99\pm7.57)\times10^{-6}\)。联合样本拟合给 \(B_2^*=(151.42\pm16.07)\times10^{-6}\)，对原方环的额外点估为 \((14.30\pm3.84)\times10^{-6}\)。合档两个方向的免配分七集合给相对增益描述下端 \(2.75\%\)。在独立 B 批，固定训练方向的 \(L(\eta)-B_r^*=(9.35\pm6.60)\times10^{-6}\)，单侧 95% 下端为 \(-3.96\times10^{-6}\)。B 的 \(r\) 区间起于 \(0.07084\)，各类 \(j_c\) 包络达到 \(0.07208\)，额外相对增益的免配分下端因此也为零。[训练 A 的报告](mixed_volume_filter_data/batch-a.json) · [独立 B 的九个矩与两种确认方式](mixed_volume_filter_data/batch-b.json)

两批、冷热、时间后半相对前半的对数比差分别为 \(-0.282\pm0.290,\ 0.237\pm0.294,\ 0.083\pm0.297\)，名义双侧 \(p=0.355,0.440,0.784\)。将共同校准换成两份独立归一档案，主比例分别为 \(0.430176\) 和 \(0.430167\)。合档的原方环重复值与上轮独立构型的同一试函数相差 \((-31.69\pm23.74)\times10^{-6}\)，已扣除共用配分带来的相关。两批分别用三核运行，整体采样约五分半。这个盒子的结果直接约束固定 \(m_0a=1\) 的候选函数。空间体积、时间圆、裸耦合及滤波宽度的其他取值仍需各自的控制。[独立归一 A](mixed_volume_filter_data/calibration-a.json) · [独立归一 B](mixed_volume_filter_data/calibration-b.json) · [原方环复测](mixed_volume_filter_data/combined.json)

## 固定阈值的交并检验

在 A、B 已揭盲后还可导出一个供新的独立留出数据使用的判据。固定响应的方向、\(j_0\ge0,\ s_0>0\) 和候选增益 \(g\ge0\)。记 \(G=B_2^*/B_r^*-1\)。若下列八个单侧余量均为正，

\[
 q_r,\qquad
 j_0M_{r,c}-C_c\quad(c=0,x,xy),\qquad
 s_0M_{r,c}-M_{f,c}\quad(c=0,x,xy),\qquad
 q_f-(j_0+\sqrt{g s_0})q_r ,
\]

则 \(G>g\)。这是因为共同凸权给 \(j\le j_0\)、\(s\le s_0\)，最后一项给 \(r-j>\sqrt{g s_0}\)，代入二元增益公式即可。若总体 Gram 秩一，则 \(r=j\)，这些条件无法同时成立。在零假设 \(G\le g\) 下，至少一个被检余量非正。规定所有八项各自都通过单侧水平 \(\alpha\) 检验才拒绝零假设，那么把真零假设拒绝的概率至多等于那一项的错误率 \(\alpha\)。这个交并检验允许八项共用同批构型，也不需要在八项间平分 \(\alpha\)。它检验一个增益命题，各余量若单独发布同时置信区间仍须另作覆盖校正。

反演可给出一个单侧增益下端。令 \(\ell(t)=\widehat q_f-t\widehat q_r-k\,s(q_f-tq_r)\)，\(k\) 是固定的单侧临界值。各分块的标准误均是半范数，其最大值也满足三角不等式。若 \(\widehat q_r-k s(q_r)>0\)，则对任意 \(h>0\)，
\[
 \ell(t+h)\ \le\ \ell(t)-h[\widehat q_r-k s(q_r)] .
\]
因此当七项固定条件都通过且 \(\ell(j_0)>0\) 时，存在唯一的 \(t_*>j_0\) 使 \(\ell(t_*)=0\)，给出下端 \((t_*-j_0)^2/s_0\)。其余情形报告零。程序以同构型线性组合的工作标准误实现，覆盖率随底层单项检验的校准而定。方向和两项阈值必须在检验样本之外固定。这个判据形成于两批数据揭盲之后，在 A、B 上代数复算属于回顾性诊断。这里独立确认的二元结论仍采用上文 B 批的预定方法。[确定性自检及可复用的交并检验](mixed_volume_filter.py)

## 重现

在项目根目录编译新旧两个可执行文件并运行以下命令。旧观测程序也单独编译用于逐块复验。全 125 个动量乘子、独立单模的两端归一、相同标签交叉均方、三类几何的局部规范变换与旧的直接时间覆盖读数通过自检。三个相同种子的独立新旧可执行文件逐块重现未滤波四矩和方格均值，最大绝对差 \(5.01\times10^{-14}\)。

```sh
g++ -std=c++17 -O3 -march=native -DNDEBUG scalar/mixed_volume_filter.cpp -o /tmp/ym-volfilter
g++ -std=c++17 -O3 -march=native -DNDEBUG scalar/mixed_volume_witness.cpp -o /tmp/ym-volraw
/tmp/ym-volfilter --check
python3 -B -m scalar.mixed_volume_filter check
python3 -B -m scalar.mixed_volume_filter check-streams --old /tmp/ym-volraw --new /tmp/ym-volfilter
python3 -B -m scalar.mixed_volume_filter run a --binary /tmp/ym-volfilter
python3 -B -m scalar.mixed_volume_filter freeze
python3 -B -m scalar.mixed_volume_filter run b --binary /tmp/ym-volfilter
python3 -B -m scalar.mixed_volume_filter analyze --batches a --output batch-a.json
python3 -B -m scalar.mixed_volume_filter analyze --batches b --output batch-b.json
python3 -B -m scalar.mixed_volume_filter analyze --batches a b --output combined.json
```

采样命令复核已有链的种子与完整性。分析可直接从 36 个压缩顺序分块档案重建。替换 `--partition batch-a.json` 或 `--partition batch-b.json` 可复算各自归一的敏感性，并以 `--output` 指定独立 JSON 文件。[原始分块、冻结文件与分析表](mixed_volume_filter_data/)
