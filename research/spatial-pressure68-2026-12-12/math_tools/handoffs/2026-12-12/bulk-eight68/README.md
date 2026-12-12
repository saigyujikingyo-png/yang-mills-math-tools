# 第 68 轮　原热浴的端点和整片后验

所有平均按真实 Wilson 平衡取，不改真空、不指定中心扇区。记 \(G\) 为紧连通半单矩阵群，\(\beta\to\infty\)，四周期至少 \(\beta^2\)，每个活动原边的单边热浴速率为一。部分结果允许连续中心，中心谱两侧同时成立时另取等长偶周期 \(L\) 且 \(\log L=O(\beta)\)。最短路线为下列四条。

1. **全场端点正谱。** [SPECTRUM (864)](SPECTRUM.md) 从实际单边重抽得到任意固定路径及任意局部收敛掩码的加权谱。[WARD (869)、(874)](WARD.md) 给固定真实开路在 \(\beta B\) 下的原未加权谱极限为单点 \(\mathcal C_\pi R_4(x,y)/6\)，扩散为 \(\mathcal C_\pi R_4(x,y)\)。[CHARGE (875)](CHARGE.md) 还给整个带电谱的共同硬下端，适用于任意 \(L^2\) 向量。
2. **只报告两整片。** [POSTERIOR (884)](POSTERIOR.md) 中固定 \(k\) 步乘积 \(H_z\) 在只给首末整片后，模有限中心，最近可见伴随估计的 \(\sqrt\beta\) 残差在共同下框的条件 \(W_2\) 极限为 \(k\mathscr G_3(z-z')\otimes I\)。三维格林核来自真实条件方差的上下端匹配。有限表可任取。标架、离散中心和准确根值的差别见该页第 3 节。
3. **整张稠密表。** [DENSE (892)–(897)](DENSE.md) 给实际整层后验的一份条件相对熵比较，依次放开原格和有限盒，每站误差趋零。还给出整层垂直乘积与两片的互信息密度，及保留真实垂直搬运后增加的信息。[SLICES (898)–(899)](SLICES.md) 与 [VOLUME (903)–(906)](VOLUME.md) 计算不报告垂直边的整片互信息和任意固定份片的总相关密度。两片的主项为
\[
     -\dim G\int\log(1-e^{-2 n\omega(q)})\frac{d^3q}{(2\pi)^3}.
\]
这里 \(n\) 是较短原时间弧，\(\cosh\omega=1+2\sum_{j=1}^3\sin^2(q_j/2)\)。
4. **只更新平行原边。** [DYNAMICS (907)–(911)](DYNAMICS.md) 给从固定时间直到全部快速费用饱和的谱。对中心平凡作用或两个端点的中性组合，极限主项是 \(k\mathcal C_\pi\langle j,\mathscr G_3 j\rangle\)。对中心作用非平凡的单条垂直积，谱无零投影，但总质量趋一的部分位于
\[
       [\exp(-C\sqrt\beta L^2),\ \exp(-c\sqrt\beta L^2)] .
\]
相同原开路在全部四轴更新下主频为常数倍 \(1/\beta\)，故两种动力学不可按单根的速率直接替换。

## 证明组件

* [LOCAL](LOCAL.md) 从紧支撑分部积分和矩形上端得到局部 Gaussian、分离位置的矩分裂以及条件散度二阶上界。[MARKER](MARKER.md) 给两片间相对伴随方向的可见标记。[SPREAD](SPREAD.md) 保留一份环境噪声，把自由终点的开路表压到三维最小流费用。
* [BLOCK](BLOCK.md) 对三维条件域和四维固定盒给条件 Gaussian、投影表熵及群商的体积归一。[POSTERIOR](POSTERIOR.md) 先用单层锐功率，再用给定全体横片后的鞅差，跨 \(k\) 层恰付 \(k\) 倍。
* [CENTER](CENTER.md) 用局部共同中心和两时耦合得到长时间保持估计。[BARRIER](BARRIER.md) 对十月型周期进一步给厚度 \(\sqrt\beta\) 的大多数站点界面下端。另一方向先在 [FRAME](FRAME.md) 用二进矩形选局部框，再由 [ORBIT](ORBIT.md) 拼成中心对数的共轭方向，在 [SWEEP](SWEEP.md) 沿球壳逐边跨越，并直接比较真实前缀的权重。
* [SOURCE](SOURCE.md) 记录来源、上游审计和限制。首项控制不提供物理时间窗上的统一余项。全规范不变激发的正质量隙仍未解决。

## 独立复算

从本目录运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

也可核对指定十月仓库的三个源文件

    OPENBLAS_NUM_THREADS=1 python3 -B check.py --source-root /path/to/OpenAI-YM-20261028

若单独复制本目录，加参数 --standalone 跳过相邻目录链接。离线脚本只检验有限恒等式、几何、数值和源版本，解析证明在各页正文。
