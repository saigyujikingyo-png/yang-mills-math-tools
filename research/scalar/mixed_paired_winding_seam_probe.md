# 四维 Wilson 绕圈参考缝的真实热响应

在 \(12^3\) 周期空间，固定四维 \(SU(2)\) 内部 Wilson 耦合 \(\beta=2.299188\)。对六步圆的一道接缝和十二步圆相隔六步的两道接缝，分别改变同一批电面的耦合 \(v\)。积分中点 \(v=\beta/2=1.149594\) 的实测熵导数为 **\(+1.1271\pm1.0787\)**，约 95% 的工作区间为 **\([-1.2471,3.5013]\)**。这里每道缝有 3456 张被改变的面。对每张面的短长圆平均之差是 \((1.631\pm1.561)\times10^{-4}\)。中点处两种几何的平均面响应都很清楚，统计精度仍未判定其差的符号。[机器表和全部分批](mixed_paired_winding_seam_probe_data/results.json) · [剩余积分与已认证的起点](mixed_paired_winding_seam.md)

## 改动的面及归一

在 \(L=12\) 的空间周期格取 \(\sigma(x,y,z)=(-1)^{z+\lfloor(x+y)/2\rfloor}\)。只将缝面中所投影空间边的两个端点异号的面改为 \(v\)。同号边有 \(V=L^3\) 条，组成 72 个长 24 的不交圈；异号边有 \(2V\) 条。其余全部时间面和空间面一直取 \(\beta\)。短圆在进入 \(t=0\) 时设置接缝，长圆在进入 \(t=0,6\) 时重复同一掩膜。记接缝上异号电面的基本表示半迹和为 \(S\)，令 \(s=2\log Z_6-\log Z_{12}\)。则
\[
 s'(v)=2E_{6,v}S-E_{12,v}(S_0+S_6).
\]
若 Wilson 作用逐面使用 \(1-\operatorname{Tr}U_p/2\)，单缝导数多出常数 \(-2V\)。两个几何的常数在此式中严格相消。\(s'/(4V)\) 是短圆每张被改面与长圆每张被改面的平均半迹之差。[公开 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L17-L74)

| 真实缝耦合 \(v\) | 短圆一缝 \(ES\) | 长圆两缝 \(E(S_0+S_6)\) | 熵导数 \(s'\) | 约 95% 工作区间 |
|:---|---:|---:|---:|:---|
| \(0\) | \(0.0790\pm0.3935\) | \(-0.6001\pm0.6086\) | \(+0.7581\pm0.9949\) | \([-1.4317,2.9479]\) |
| \(\beta/2\) | \(1177.0824\pm0.4177\) | \(2353.0376\pm0.6826\) | \(+1.1271\pm1.0787\) | \([-1.2471,3.5013]\) |
| \(\beta\) | \(2080.3665\pm0.2688\) | \(4160.8509\pm0.4302\) | \(-0.1180\pm0.6886\) | \([-1.6336,1.3976]\) |

在 \(v=0\) 时，对一层缝上全部时间链接作中心变换 \(q_x\mapsto\sigma(x)q_x\)，同号面的作用逐面保持，异号面全部反号。在十二步圆可分别翻转两道缝。故两个缝面的真均值以及 \(s'(0)\) 均精确为零。未经条件平均的零点导数为 \(+1.3409\pm1.8010\)，条件平均的零点读数见表。两种抽样对照都保留了有限样本涨落。

## 条件平均保留真实长短缝的符号

在某一缝上取空间棋盘的一种颜色。给定其余链接，这一色的全部时间链接彼此条件独立；每张被改动的电面恰含其中一条。写 \(H_x=\sum_{p\ni x}\beta_p u_{p,x}\) 为取各面真实耦合的四元数 staple，\(J_x=\sum_{p\ni x,\,p\text{ 为被改面}}u_{p,x}\)。对归一 Haar 密度 \(\propto e^{q_x\cdot H_x}\)，
\[
 E(q_x\mid\mathrm{rest})=\frac{I_2(k_x)}{k_x I_1(k_x)}H_x,\quad k_x=|H_x|.
\]
在 \(k_x=0\) 时标量系数取连续值 \(1/4\)。将 \(S\) 对一色精确积分，得到该色 \(\sum_x I_2(k_x)H_x\cdot J_x/[k_xI_1(k_x)]\)。正式估计再将两色的条件均值取平均。在 \(v=\beta\) 的普通圆上，时间与空间平移及三条空间轴置换不改变测度；因此用 \(2V\) 乘全圆所有电面的平均半迹估计每道缝，仍对应同一个 \(S\)。中点使用实际掩膜的面。长圆两缝先在同一构形中相加，短长圆才按独立样本比较。

在中点，条件平均将短、长圆读数的单构形链内方差分别降至原来的 0.512 和 0.523。未经条件平均的中点导数为 \(+2.4627\pm1.5535\)，与主估计的配对差（主减原）为 \(-1.3355\pm0.8998\)。长圆两缝分开为 1176.8364 与 1176.2012，配对差 \(+0.6352\pm0.8511\)。在均匀终点，遍历全圆电面的主读数相对只读两道固定缝的条件估计改变 \(+1.4003\pm1.0656\)。[逐面及解析积分实现](mixed_paired_winding_seam_probe.cpp) · [预定取样及分析口径](mixed_paired_winding_seam_probe_data/design.md)

每一裸缝耦合、每一时间周期各用 12 条独立链，合计 72 条。每组前、后六条分别预热 256、512 遍，均三冷三热。每链保留 192 个读数，间隔四遍完整热浴。主标准误在各几何上取整链与 48 读数时块所得两者中较大者，再将短长两个几何的方差相加，工作区间用 \(t_{11}\)。中点两预热批分别为 \(+0.939\pm1.788\)、\(+1.316\pm1.299\)，冷、热为 \(-0.350\pm1.473\)、\(+2.604\pm1.844\)，生产后减前的配对差为 \(-2.005\pm2.447\)。六进程完成主试验耗时 74.5 秒。有限链区间没有确定性覆盖率。

三处导数之间的变化仍未知。在参考路线给出的细化极限中，剩余熵预算量级约 0.0194。只作分辨率比较，将其除以本粗格的完整耦合宽度为 0.00844，约为本次中点标准误的 1/128。一个中点或三个采样点均不足以限制整段面积。均匀终点给这里指定的缝面方向导数，沿全部面共同改变裸耦合是另一种路径。

## 结构对称性可直接测量零点曲率

在零点，每一个保留圈的全部缝上时间链接可乘以各自独立的中心符号。把每道缝上的异号面按其端点圈组成的无序对 \(i,j\) 分组，记原始半迹和为 \(h_{ij}\)。商图有 144 条不同边，每组 24 张面。固定原链接后，\(S\) 在这些中心变换下成为 \(\sum h_{ij}\epsilon_i\epsilon_j\)。不同商边的符号乘积正交，故
\[
 E_\epsilon S^2=\sum_{ij}h_{ij}^2.
\]
两道缝的中心群独立，平均后 \(S_0S_6\) 的项消失。这就在真实四维格上给出
\[
 s''(0)=2E_6\sum_{ij}h_{ij}^2
       -E_{12}\sum_{u=0,6}\sum_{ij}h_{ij,u}^2.
\]
正规化后的单边电卷积若含 \(z(v)\) 的零点曲率，两边面数一致，其项也精确相消。

| 零点读数 | 估计 | 工作标准误 |
|:---|---:|---:|
| 短圆单缝方差 | 994.8952 | 2.7686 |
| 长圆双缝总方差 | 1995.4256 | 2.9798 |
| \(s''(0)\)，中心群平均 | −5.6351 | 6.2881 |
| \(s''(0)\)，直接用 \(S^2\)、\((S_0+S_6)^2\) | +69.2800 | 85.8926 |

中心平均将本次曲率读数的标准误缩小约 13.7 倍。约 95% 的工作区间仍为 \([-19.4752,8.2050]\)。两预热批的曲率为 \(-4.494\pm8.883\) 和 \(-6.776\pm9.483\)。长圆原始双倍交叉项为 \(-39.912\pm48.745\)，经独立中心平均则逐构形为零。[零点补充登记](mixed_paired_winding_seam_probe_data/zero_curvature_design.md) · [各组原始与中心读数](mixed_paired_winding_seam_probe_data/zero_curvature.json)

第一次试用独立编译的热浴副本按同一种子重放时，优化后的场轨迹在预热后已分叉，首链的原 \(S\) 最大差为 164.17。正式曲率改由原热浴入口调用单独编译的只读观测器。全部 24 条主轨迹的每个原始输出字节均与冻结文件一致，第二种几何遍历逐样本复算 \(S\) 的最大差为 \(4.20\times10^{-13}\)。失败的试录保留为目录中的 \(\texttt{curvature\_n*}\)，正式读数来自另存的 \(\texttt{curvature\_replay\_n*}\)。[24 条解压主输出指纹](mixed_paired_winding_seam_probe_data/zero_primary_replay_sha256.json) · [只读回调](mixed_paired_winding_seam_probe_observer.cpp)

## 与空间体积成比例的零点曲率估计

再给出一个与有限抽样无关的界。固定其余全部链接，\(v=0\) 时该缝上各保留圈的时间链接分别服从一个长度 \(s=2L\) 的独立环权。设
\[
 \eta_d=\sum_{h\ge2}h^2[I_h(\beta)/I_1(\beta)]^d.
\]
沿一个保留圈积分 \(d\) 步，给出带固定左右背景的归一电卷积 \(k_d\)。左右乘积只平移卷积变量，角色展开给逐点 \(|k_d-1|\le\eta_d\)。整圈归一常数 \(Z_{\mathrm{ring}}\ge1-\eta_s\)。以下取 \(\eta_s<1\)。

两个异号面 \(e,f\) 只有连同一对保留圈时可有非零条件关联。取其中一圈。若两个面在该圈的端点不同，令 \(d\) 为圈内较短距离。两端点的联合密度为 \(k_d k_{s-d}/Z_{\mathrm{ring}}\)，背景保留在两段卷积内。用常数 \(1/Z_{\mathrm{ring}}\) 替换此密度后，\(P_eP_f\) 对这两个独立 Haar 变量的积分为零，因为每个变量各出现一次。真实两点密度与此常数的 \(L^1\) 距离至多 \((\eta_d+\eta_{s-d}+\eta_d\eta_{s-d})/(1-\eta_s)\)。保留原概率密度也给界 1，故取
\[
 q(0)=1,\qquad q(d)=\min\left(1,
 \frac{\eta_d+\eta_{s-d}+\eta_d\eta_{s-d}}{1-\eta_s}\right)\quad(d>0).
\]
对于另一圈可分别作同样替换。两圈因子独立，任一因子换成上述常数时积分都为零，\(|P_eP_f|\le1\)。故两个圈内距离分别为 \(d_1,d_2\) 时，\(|E(P_eP_f\mid\mathrm{rest})|\le q(d_1)q(d_2)\)。共端点用 \(q(0)=1\)。将该界在全部商图边及所属有序面配对上求和，即得单缝方差上界 \(B_L\)，对任意短、长圆外侧背景都相同。双缝的混合项为零，而两种方差各非负，因此 \(|s''(0)|\le2B_L\)。

| 空间与裸耦合 | 单缝方差上界 \(B_L\) | \(\lvert s''(0)\rvert\) 上界 |
|:---|---:|---:|
| \(12^3,\ 2.299188\) | 19260.833 | 38521.666 |
| \(24^3,\ 2.510363\) | 161344.481 | 322688.962 |

表内只有第一行对应本次抽样。两行的确定数均由有理数的正项 Bessel 级数、几何尾和与真实圈内距离枚举向上取整得到。粗格实际枚举 \(144\cdot24^2\) 个有序面对。[确定性计算](mixed_paired_winding_seam_probe_bound.py) · [距离重数和逐距上界](mixed_paired_winding_seam_probe_data/zero_bound.json) · [NIST 的 Bessel 级数](https://dlmf.nist.gov/10.25.E2)

对给定异号边和指定邻圈，该圈每个顶点至多接两条属于这对圈的异号边。因而也有较粗的 \(B_L\le 2(2V)[1+2\sum_{d=1}^{L}q(d)]\)。用 \(I_h/I_1\le e^{-(h-1)\alpha}\)、\(\alpha=\operatorname{arsinh}(3/(2\beta))\)。当 \(d\alpha\ge1\) 时，\(\eta_d\le C e^{-d\alpha}\)，来自 \(\sum_{h\ge2}h^2 e^{-(h-1)d\alpha}\) 的几何和。若 \(L/(1+\beta)\to\infty\)，则 \(1-\eta_{2L}\) 有统一正下端，前 \(O(1+1/\alpha)\) 个距离付 1，其余成几何尾。得到真实四维参考缝的 \(\lvert s''(0)\rvert=O(V(1+\beta))\)。这个二阶零点估计仍允许非零 \(v\) 的高阶响应，不能单独控制剩余物理积分。[相邻 Bessel 比在本参考中的界](mixed_paired_winding_seam.md)

## 复算

从仓库根目录读取归档原始观测并重算所有表格：

```bash
OPENBLAS_NUM_THREADS=1 python3 scalar/mixed_paired_winding_seam_probe.py
OPENBLAS_NUM_THREADS=1 python3 scalar/mixed_paired_winding_seam_probe_zero.py
python3 scalar/mixed_paired_winding_seam_probe_bound.py
```

在新的输出目录从种子复现，需先产生主组，再产生只读回调组。程序会逐字节核验两次的主输出。

```bash
g++ -O3 -march=native -std=c++17 scalar/mixed_paired_winding_seam_probe.cpp -o /tmp/ym_winding_probe
g++ -O3 -march=native -std=c++17 -DYM_WINDING_PROBE_OBSERVER scalar/mixed_paired_winding_seam_probe.cpp scalar/mixed_paired_winding_seam_probe_observer.cpp -o /tmp/ym_winding_observe
/tmp/ym_winding_probe check
export YM_WINDING_SEAM_PROBE_DIR=/tmp/ym_winding_probe_replay
python3 scalar/mixed_paired_winding_seam_probe_run.py /tmp/ym_winding_probe --workers 6
OPENBLAS_NUM_THREADS=1 python3 scalar/mixed_paired_winding_seam_probe_zero.py --run /tmp/ym_winding_observe --workers 6
OPENBLAS_NUM_THREADS=1 python3 scalar/mixed_paired_winding_seam_probe.py
```

两个时间周期的全部加权链接都与逐面作用差对照，最大误差 \(7.11\times10^{-15}\)。目标几何、规范变换和每个被翻转面的符号也已逐面检查。不同编译器或浮点平台可能产生不同的热化轨迹。[主数据及源程序散列](mixed_paired_winding_seam_probe_data/sha256.json) · [曲率数据及源程序散列](mixed_paired_winding_seam_probe_data/zero_sha256.json)
