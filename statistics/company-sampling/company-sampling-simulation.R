# Run from statistics/company-sampling/: Rscript company-sampling-simulation.R
library(ggplot2)
set.seed(20261214)
p <- 0.5
rho <- 0.2
m <- 20
runs <- 10000
margin <- 0.03
n0 <- qnorm(.975)^2 * p * (1-p) / margin^2
deff <- 1 + (m-1)*rho
companies <- ceiling(n0 * c(1, deff) / m)
cluster_rates <- function(k) {
  concentration <- 1/rho - 1
  probs <- rbeta(runs*k, p*concentration, (1-p)*concentration)
  counts <- rbinom(runs*k, m, probs)
  rowMeans(matrix(counts, nrow=runs)) / m
}
rates <- list(rbinom(runs, ceiling(n0), p)/ceiling(n0),
              cluster_rates(companies[1]), cluster_rates(companies[2]))
panels <- c(sprintf("Independent records: n = %s", format(ceiling(n0),big.mark=",")),
            sprintf("Unadjusted clusters: %d companies × %d records", companies[1], m),
            sprintf("Adjusted clusters: %d companies × %d records", companies[2], m))
df <- data.frame(rate=100*unlist(rates), design=factor(rep(panels,each=runs),levels=panels))
hits <- vapply(rates,function(x) mean(abs(x-p)<=margin+1e-12),numeric(1))
annotations <- data.frame(design=factor(panels,levels=panels),label=sprintf("%.1f%%\nwithin target",100*hits))
# Laid out for an 800px-wide blog column: panels stacked on a shared x-axis.
fig <- ggplot(df,aes(rate,colour=design)) +
  annotate("rect",xmin=47,xmax=53,ymin=-Inf,ymax=Inf,fill="#e5edf2") +
  geom_vline(xintercept=50,linetype="dashed") +
  geom_density(bw=.3,linewidth=1) +
  geom_text(data=annotations,aes(x=61.5,y=.17,label=label),inherit.aes=FALSE,
            hjust=1,size=4.6,lineheight=.95) +
  facet_wrap(~design,ncol=1) +
  scale_colour_manual(values=c("#2672AB","#C58715","#AD3873"),guide="none") +
  scale_x_continuous(breaks=c(40,47,50,53,60)) +
  labs(title="How does sampling by company affect precision?",
       subtitle="True acceptance rate: 50% (dashed). Target range: 47–53% (shaded).\n10,000 simulations per design.",
       x="Estimated acceptance rate (%)",y="Density",
       caption="Within-company correlation = 0.20 for both cluster designs.\nEach sampled company contributes 20 records.") +
  theme_minimal(base_size=15) +
  theme(panel.grid.minor=element_blank(),plot.caption=element_text(hjust=0),
        plot.title.position="plot",plot.caption.position="plot",
        strip.text=element_text(hjust=0,face="bold"))
ggsave("company-sampling-simulation.png",fig,width=8,height=8,dpi=200,bg="white")
print(hits)
