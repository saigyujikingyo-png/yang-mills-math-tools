# Mathematical tools / 数学工具

## 组合路线

### 独立正桥的签名见证与有限时间圆的符号损失

[sampling](methods/sampling.md) → [phase-test](methods/phase-test.md)

复制法记 e 为按 g²/u 加权的中心符号最优错误率，u=E g²>0，P 为非负见证所得有符号信号的正部，Q 为见证平方的第三中心条件权。若 P²≤2uQe，且证实 0≤l≤P、uQ≤C、C>0、2Cd≤l²，则 replica_error_budget 给出 d≤e。等先验的两种端点律的共同质量为 2e。该 e 给中心前相对损失下界。

第 162 阶段的同圆 H 乘积使用两臂振幅加权的端点律 Γ，每段需估计 EΓ p。第 163 阶段的 e 按中心平方加权。若要把 e 代入 H 乘积，还需两种权重间的比较。走变圆中心路线则保留换圆因子；两条路线的物理输入都需要沿细化和扩盒一致。

阶段摘要导航

- 第 160–161 阶段　在每张参考片上中心化签名，在匹配格上测八标签中心前损失；保留所用分支的配分归一。
- 第 162–162 阶段　固定一个完整时间圆。每段的两臂加权抵消量控制 H 的留存因子，有限段乘积可用主控的 telescope 和共享库的 circle_loss_product 核验。
- 第 163–163 阶段　保持端点 Y、参考片 z 和分支 r 一致，条件独立抽取两至三个中心。用真实短臂的签名乘积给最优辨认错误率下界。

### 从双端点损失，经换圆代价，到局域谱阈值

[sampling](methods/sampling.md) → [phase-test](methods/phase-test.md)

先在同一长圆取得绝对损失下界 L 和中心二阶矩上界 U，认证相对损失 d。使用残余力时，选同一损失及归一，把残余协方差和条件均方分母的上界接入 band_witness_gain。然后保持空间和裸耦合固定，使用短圆到长圆早片的分布改变因子上界 Aⱼ，逐段相乘 (1−dⱼ)Aⱼ。对同一签名，若短圆签名二阶矩有正下界 l，长圆早片二阶矩有上界 h，可取 Aⱼ=h/l。四角与八标签读数各自须使用对应的中心归一。

固定正物理带厚 t 和空间移距、初始物理周长约为 θP（0<θ<1）。沿原格距再体积的限序，须证明这些因子的平均负对数下极限为 γ>0。工作稿由此给各支撑相 Δᵢ≥(1−θ)γ/(2t)。每个有限步证书以给定的总体上、下界为前提。

阶段摘要导航

- 第 113–121 阶段　移位热响应、低能动量窗及开放弧的局限。检查计算使用的时间长度是固定物理长度还是随格距趋零。
- 第 122–130 阶段　三种正接缝、同圆的有符号投影及逐段方差损失。核对空间移距、共同圆周和条件路径律。
- 第 131–141 阶段　匹配粗细格、平滑方环、自由场对照和换圆曲率。中心损失与延长圆周的配分代价可分别估计。
- 第 142–150 阶段　整带作用力、扩大盒、磁作用约束及动量滤波。比较跨盒探针时需固定物理定义和归一。
- 第 151–156 阶段　平均力最小分母、两层条件积分和完整带内更新。核对残余协方差、同场分母及统计区间。
- 第 157–159 阶段　中心方向字典、独立留出的端点字典及两圆的单侧变分界。分别估计条件损失和延长时间圆的代价。

### 截断热迹或中性墙 → 零通量短圆 → 指定相

[spin-cutoff](methods/spin-cutoff.md) → [neutral-wall](methods/neutral-wall.md) → [flux](methods/flux.md) → [short-circle](methods/short-circle.md)

谱分支中，截断矩阵和原矩阵的 n、2n 热迹共用同一格距、同一空间及投影。墙分支用原先的中性正路径律。两种输入不必同时证明。

在对数增长的正物理时长上得 d+2e≤L^(−s+o(1))，或直接给中性墙的总条件距离这个量级的上界。

### 墙轨道 → 条件块误差 → 短圆热纯度 → 原纯相

[wall](methods/wall.md) → [block-purity](methods/block-purity.md) → [short-circle](methods/short-circle.md) → [thermal-limit](methods/thermal-limit.md)

同一 SU(2) 裸轨迹和原提取。墙和块使用同一个真实细块前缀。固定 P 先取 a→0，之后增大 P。

若每块对整张对面片在 Cℓ log L 的短圆达到 L^(−v+o(1)) 且 v>3，就有 s=v−3 和 m≥s/(Cℓ)。剩余输入是墙上实际红外动力学。

### 真实四切片比较 → 有限真空隙 → 指定相

[open-block](methods/open-block.md) → [bridge](methods/bridge.md) → [limit-counterexample](methods/limit-counterexample.md) → [thermal-limit](methods/thermal-limit.md)

匹配闭空间、格距标度与物理厚度；开放小图只校准第一步。

既要全空间一致的 c<1/2，又要原圆真空占比趋 1 或有足够的重整化场控制。

### 正扭曲迹 → 中性短圆估计 → 局域场谱隙

[flux](methods/flux.md) → [finite-spectra](methods/finite-spectra.md) → [thermal-limit](methods/thermal-limit.md)

只对中心投影后的同一转移应用谱算术，返回全模型时使用 flux 卡的局域词守通量论证。

中性 1−u₀(n) 的正物理速率。全迹允许跨通量近简并。

### 指定相中的稠密场词 → 正质量处的零值

[phase-test](methods/phase-test.md) → [limit-counterexample](methods/limit-counterexample.md)

两簇须来自同一相，全部局域谱由同一稠密词族覆盖。

从真实红外动力学推出 Jᵢ(M)=0。高质量壳积分可作归一校验。

## 具体工具

- [把有限电表示的纯度证书传回原转移](methods/spin-cutoff.md)　工作稿的热迹比较；误差合成已形式化
- [零中心通量下的两条红外检验](methods/neutral-wall.md)　工作稿中的组合判据
- [局部复制交换中的紫外边界代价](methods/swap-boundary.md)　工作稿中的反向估计
- [从完整 Wilson 块移到薄带内的墙轨道](methods/wall.md)　工作稿中的归约
- [由条件块距离加出全周期纯度误差](methods/block-purity.md)　工作稿中的条件不等式，常数组合已形式化
- [短时间圆的纯度误差推出物理质量阈值](methods/short-circle.md)　工作稿中的条件定理
- [有限谱的精确有理纯度与长圆证书](methods/finite-spectra.md)　Lean 形式化
- [用同一周期的分离四词传递有限体积真空隙](methods/thermal-limit.md)　工作稿中的条件定理
- [四张真实切片的最坏钉端最大相关](methods/bridge.md)　工作稿中的条件定理
- [从共边方格检验边界影响](methods/open-block.md)　受限几何的数值证书
- [用中性电通量扇区覆盖局域场](methods/flux.md)　工作稿中的条件定理
- [尺度反检验，过短的时间圆容纳很多激发](methods/mesoscopic.md)　工作稿中的适用范围障碍
- [指定纯相的两体质量壳和移位热动量判据](methods/phase-test.md)　研究工作稿中的两项谱判据
- [有限真空隙与钉端收缩仍可丢失到极限](methods/limit-counterexample.md)　工作稿中的正转移反例
- [Wilson 格的双端点探针与带内条件均方](methods/sampling.md)　有限格统计证据和经 Lean 核验的条件不等式
