require("tidyverse")
Rcpp::sourceCpp("functions.cpp")

wno.origin = as.Date("2018-01-01")
date_to_wno = function(Date){
	floor(as.integer(Date-wno.origin)/7) + 1
}
ymd_to_wno = function(year,month,day){
	date_to_wno(as.Date(sprintf("%d-%02d-%02d",year,month,day)))
}
yw_to_wno = function(year,week){
	date_to_wno(as.Date(sprintf("%d-01-04",year)) )-1 + week
}
wno_to_date = function(wno){
	return(data.frame(from=as.Date(wno.origin+7*(wno-1)),to=as.Date(wno.origin+7*(wno-1)+6)))
}
wno_to_start_date = function(wno){
	return(as.Date(wno.origin+7*(wno-1)))
}

# NB1 parameter constraints and likelihood checks.
kb_min = 1e-8
parameter_caps = c(beta0=20, zeta12=log(15), zeta23=log(15), p=1, n=100,
				   ka=10, kb=0.01, hA=1e5, hB=1e3, I0=1, r=1e10, ga=Inf)

active_parameters = function(model,z3){
	c("beta0","zeta12",if(z3) "zeta23","I0","r",
	  if(model=="full") c("p","n","ka","kb"),
	  if(model=="gm") "ga" else c("hA","hB"))
}

# Exact endpoints are permitted as results, but not as logit initial values.
interior_start = function(p,model,z3){
	for(k in active_parameters(model,z3)){
		hi = parameter_caps[k]; v = p[[k]]
		if(length(v)!=1L||!is.finite(v)) return(NULL)
		if(k=="kb" && v<=kb_min) v = kb_min*(1+1e-8)
		if(v<=0) v = if(k=="n") 1e-8 else 1e-30
		if(is.finite(hi)&&v>=hi) v = hi*(1-1e-8)
		p[[k]] = unname(v)
	}
	if(z3){
		total = p$zeta12+p$zeta23
		hi = parameter_caps[["zeta12"]]*(1-1e-8)
		if(total>hi){
			p$zeta12 = p$zeta12*hi/total
			p$zeta23 = p$zeta23*hi/total
		}
	}
	p
}

nb1_terms = function(y,mu,r){
	if(!is.finite(r)||r<=0||any(!is.finite(mu))||any(mu<0))
		return(rep(Inf,length(y)))
	out = numeric(length(y))
	zero = mu==0
	out[zero] = ifelse(y[zero]==0,0,Inf)
	if(any(!zero))
		out[!zero] = -dnbinom(y[!zero],size=mu[!zero]*r,mu=mu[!zero],log=TRUE)
	out
}

mle_grid = function(model){
	if(model=="full") expand.grid(rho=1:28,tau=1:60)[c("tau","rho")] else
	if(model=="nb") data.frame(tau=0L,rho=1:28) else data.frame(tau=0L,rho=0L)
}

mle_context = function(model,population,weekly_cases,stringency_index,
					   absolute_humidity,infection_to_report,google_mobility,testing_policy){
	days = length(weekly_cases)*7L+28L
	stopifnot(length(stringency_index)==days+29L,length(testing_policy)==days+29L,
			  length(absolute_humidity)==days+1L,length(google_mobility)==days+1L,
			  length(infection_to_report)==29L)
	z3 = any(testing_policy>2)
	other = list(stringency_index,testing_policy,infection_to_report,
				 absolute_humidity,google_mobility,weekly_cases,population,10,28)
	evaluate = function(p) do.call(lambdaSIR_Ox6_eval,c(unname(p[c(
		"tau","rho","beta0","epsilon","gamma","zeta12","zeta23","p","n",
		"ka","kb","hA","hB","ga","I0","r")]),other))
	optimize = function(p){
		keys = c(if(model=="full") "tau",if(model!="gm") "rho",
				 "beta0","epsilon","gamma","zeta12",if(z3) "zeta23",
				 if(model=="full") c("p","n","ka","kb"),
				 if(model=="gm") "ga" else c("hA","hB"),"I0","r")
		fn = get(paste0("lambdaSIR_Ox6_optim_",model,if(z3) "Z3" else "Z2"))
		do.call(fn,c(unname(p[keys]),other,list(1e5,1e-12)))
	}
	valid = function(p,e){
		keys = active_parameters(model,z3)
		fixed = c("tau","rho","epsilon","gamma",if(model!="full") c("p","n","ka","kb"),
				  if(!z3) "zeta23",if(model!="gm") "ga" else "hB")
		if(!all(vapply(fixed,function(k) length(p[[k]])==1L&&is.finite(p[[k]]),logical(1)))||
		   (model=="gm"&&!identical(p$hA,Inf))) return(FALSE)
		if(!all(vapply(keys,function(k){
			v=p[[k]]; length(v)==1L && is.finite(v) && v>=0 &&
				v<=parameter_caps[k]*(1+1e-12)
		},logical(1)))||p$r<=0||length(e$eval)!=1L||!is.finite(e$eval)||e$eval<0)
			return(FALSE)
		if(model=="full" && p$kb<kb_min) return(FALSE)
		if(p$zeta12+p$zeta23>parameter_caps[["zeta12"]]*(1+1e-12)) return(FALSE)
		fields = c("est","S","E","I","J","C","K","beta","Intervention","Behaviour",
				   "Environment","Mobility")
		if(!all(fields %in% names(e))||!all(vapply(e[fields],function(x) length(x)>0L&&all(is.finite(x)),logical(1)))||
		   any(e$est<0)||any(e$S<0)||any(e$E<0)||any(e$I<0)||
		   length(e$est)!=length(weekly_cases)) return(FALSE)
		terms = nb1_terms(weekly_cases,e$est,p$r)
		length(terms)==length(e$each_eval)&&all(is.finite(terms))&&
			max(abs(terms-e$each_eval))<=1e-5&&abs(sum(terms)-e$eval)<=1e-5
	}
	list(z3=z3,evaluate=evaluate,optimize=optimize,valid=valid,y=weekly_cases)
}

# Retain only valid, converged solutions.
mle_try = function(best,p,ctx){
	ans = tryCatch(ctx$optimize(p),error=function(e) NULL)
	q = ans$prm
	e = if(!is.null(q)) tryCatch(ctx$evaluate(q),error=function(e) NULL) else NULL
	ok = !is.null(e)&&ctx$valid(q,e)&&isTRUE(q$tau==p$tau)&&isTRUE(q$rho==p$rho)&&
		 isTRUE(abs(ans$var_eval-e$eval)<=1e-5)
	if(ok && isTRUE(ans$success) && e$eval<best$evals$eval){
		best$ans = ans
		best$evals = e
	}
	best
}

empty_fit = function(){
	list(ans=NULL,evals=list(eval=Inf),accepted=0L,candidates=0L)
}

# Latin hypercube sampling.
lhs_starts = function(model,z3,tau,rho,seed,size=256L){
	low = c(beta0=.1,zeta12=0,zeta23=0,p=.05,n=.01,ka=1e-10,
			kb=kb_min,hA=.01,hB=1e-6,ga=.01,I0=1e-12,r=.1)
	high = parameter_caps
	high[c("ga","I0","r","p")] = c(10,1e-3,1e3,.95)
	keys = active_parameters(model,z3)
	set.seed(seed)
	u = lhs::randomLHS(size,length(keys))
	u[] = pmin(pmax(u,1e-12),1-1e-12)
	colnames(u) = keys
	for(k in keys){
		a = low[k]; b = high[k]
		u[,k] = if(k %in% c("zeta12","zeta23","p")) a+u[,k]*(b-a) else
			exp(log(a)+u[,k]*log(b/a))
	}
	# Uniform mapping onto the feasible zeta triangle.
	if(z3){
		total = sqrt(u[,"zeta12"] / parameter_caps["zeta12"])*parameter_caps["zeta12"]
		fraction = u[,"zeta23"] / parameter_caps["zeta23"]
		u[,"zeta12"] = total*fraction
		u[,"zeta23"] = total-u[,"zeta12"]
	}
	lapply(seq_len(size),function(i){
		p = list(tau=tau,rho=rho,beta0=1,epsilon=1/3.7,gamma=1/3.5,
				 zeta12=0,zeta23=0,p=0,n=1,ka=0,kb=1,
				 hA=if(model=="gm") Inf else 0,hB=0,ga=0,I0=1e-8,r=1)
		p[keys] = as.list(u[i,])
		p
	})
}

# Conditional initialization of r.
initial_r = function(p,y,mu){
	if(length(mu)==length(y)&&all(is.finite(mu))&&all(mu>=0)){
		loss = function(logr){
			x = sum(nb1_terms(y,mu,exp(logr)))
			if(is.finite(x)) x else 1e100
		}
		fit = stats::optimize(loss,c(log(1e-10),log(1e10*(1-1e-8))),tol=1e-7)
		if(fit$objective<1e90) return(exp(fit$minimum))
	}
	positive = y[y>0]
	if(length(positive)) p$r = p$r/median(positive)
	min(max(p$r,1e-10),1e10*(1-1e-8))
}

mle_seed = function(region,model,i,batch){
	regions = c("England","Florida","HongKong","NewYork","Qatar","Tokyo","Victoria")
	model_id = match(model,c("full","nb","gm"))
	region_id = match(region,regions)
	# Distinct batch seeds per grid.
	as.integer((region_id-1L)*10000000L+(model_id-1L)*1000000L+i*256L+batch+1L)
}

# Extend the deterministic LHS sequence.
lhs_search = function(best, target, region, model, i, tau, rho, ctx, seed_offset=0L){
	batch_size = 256L
	max_candidates = 65536L
	last_batch = -1L
	while(best$accepted<target){
		if(best$candidates>=max_candidates) stop("Finite LHS candidate limit: ",region," ",model," tau=",tau," rho=",rho)
		batch = best$candidates%/%batch_size
		if(batch!=last_batch){
			starts = lhs_starts(model,ctx$z3,tau,rho,mle_seed(region,model,i,batch)+seed_offset,batch_size)
			last_batch = batch
		}
		p = interior_start(starts[[best$candidates%%batch_size+1L]],model,ctx$z3)
		stopifnot(!is.null(p))
		best$candidates = best$candidates+1L
		p$r = initial_r(p,ctx$y,ctx$evaluate(p)$est)
		e = ctx$evaluate(p)
		if(!is.finite(e$eval)) next
		stopifnot(ctx$valid(p,e))
		best$accepted = best$accepted+1L
		best = mle_try(best,p,ctx)
	}
	best
}

# Synchronous warm starts from the previous pass.
warm_start = function(best, grid, i, previous, model, ctx){
	tau = grid$tau[i]
	rho = grid$rho[i]
	neighbors = which(abs(grid$tau-tau)+abs(grid$rho-rho)==1L)
	for(j in neighbors){
		donor = previous[[j]]
		if(is.null(donor$ans)) next
		p = donor$ans$prm
		p$tau = tau
		p$rho = rho
		p = interior_start(p,model,ctx$z3)
		if(is.null(p)||!ctx$valid(p,ctx$evaluate(p))) next
		best = mle_try(best,p,ctx)
	}
	best
}

# Warm start from the preceding forecast origin.
pred_time_start = function(best,donor,model,ctx){
	if(is.null(donor$ans)) return(best)
	p = interior_start(donor$ans$prm,model,ctx$z3)
	if(!is.null(p)&&ctx$valid(p,ctx$evaluate(p))){
		best = mle_try(best,p,ctx)
	}
	best
}

grid_search = function(model,region,ctx,n_starts,week=0L,earlier=NULL){
	grid = mle_grid(model)
	best = lapply(seq_len(nrow(grid)),function(i) empty_fit())
	sizes = c(64L,128L,256L,512L,1024L,2048L)
	for(target in sizes[sizes<=n_starts]){
		for(i in seq_len(nrow(grid))){
			best[[i]] = lhs_search(best[[i]],target,region,model,i,
								  grid$tau[i],grid$rho[i],ctx,
								  seed_offset=week*100000000L)
			if(week>0L) best[[i]]$evals = list(eval=best[[i]]$evals$eval)
		}
	}
	if(!is.null(earlier)){
		for(i in seq_len(nrow(grid))){
			best[[i]] = pred_time_start(best[[i]],earlier[[i]],model,ctx)
			best[[i]]$evals = list(eval=best[[i]]$evals$eval)
		}
	}
	if(model!="gm"){
		for(round in 1:5){
			previous = best
			for(i in seq_len(nrow(grid))){
				best[[i]] = warm_start(previous[[i]],grid,i,previous,model,ctx)
				if(week>0L) best[[i]]$evals = list(eval=best[[i]]$evals$eval)
			}
		}
	}
	for(i in seq_len(nrow(grid))){
		f = best[[i]]
		stopifnot(f$accepted==n_starts,isTRUE(f$ans$success),is.finite(f$evals$eval),
				  f$ans$prm$tau==grid$tau[i],f$ans$prm$rho==grid$rho[i])
		best[[i]]$tau = grid$tau[i]
		best[[i]]$rho = grid$rho[i]
		best[[i]]$trial = f$accepted
	}
	best
}

estimate_model = function(model,region_name,ctx,trial_len){
	stopifnot(model %in% c("full","nb","gm"),trial_len==2048L)
	grid = mle_grid(model)
	best = grid_search(model,region_name,ctx,trial_len)
	evalmap = data.frame(i=seq_len(nrow(grid)),grid,
						 eval=vapply(best,function(x) x$evals$eval,numeric(1)))
	if(model=="nb") evalmap$tau = NULL
	list(data=if(model=="gm") best[[1L]] else list(evalmap=evalmap,best=best))
}

estimate_full = function(population, wno_beg, wno_end, weekly_cases , stringency_index , absolute_humidity, infection_to_report, google_mobility, trial_len, testing_policy, region_name){
	ctx = mle_context("full",population,weekly_cases,stringency_index,
					  absolute_humidity,infection_to_report,google_mobility,testing_policy)
	estimate_model("full",region_name,ctx,trial_len)
}

estimate_gm = function(population, wno_beg, wno_end, weekly_cases , stringency_index , absolute_humidity, infection_to_report, google_mobility, trial_len, testing_policy, region_name){
	ctx = mle_context("gm",population,weekly_cases,stringency_index,
					  absolute_humidity,infection_to_report,google_mobility,testing_policy)
	estimate_model("gm",region_name,ctx,trial_len)
}

estimate_nb = function(population, wno_beg, wno_end, weekly_cases , stringency_index , absolute_humidity, infection_to_report, google_mobility, trial_len, testing_policy, region_name){
	ctx = mle_context("nb",population,weekly_cases,stringency_index,
					  absolute_humidity,infection_to_report,google_mobility,testing_policy)
	estimate_model("nb",region_name,ctx,trial_len)
}

predict_model = function(model,region_name,mle,population,weekly_cases,stringency_index,
						  absolute_humidity,infection_to_report,google_mobility,testing_policy){
	grid = mle_grid(model)
	p = if(model=="gm") mle$ans$prm else
		mle$best[[mle$evalmap$i[which.min(mle$evalmap$eval)]]]$ans$prm
	fixed = which(grid$tau==p$tau & grid$rho==p$rho)
	stopifnot(length(fixed)==1L,length(weekly_cases)>16L)
	context = function(week){
		n = length(weekly_cases)-week
		mle_context(model,population,head(weekly_cases,n),
					head(stringency_index,length(stringency_index)-7L*week),
					head(absolute_humidity,length(absolute_humidity)-7L*week),
					infection_to_report,head(google_mobility,length(google_mobility)-7L*week),
					head(testing_policy,length(testing_policy)-7L*week))
	}
	earlier = NULL
	rows = list()
	for(week in 16:1){
		train = context(week)
		fits = grid_search(model,region_name,train,256L,week,earlier)
		earlier = fits
		target = context(week-1L)
		j = length(target$y)
		loss = vapply(fits,function(f) f$evals$eval,numeric(1))
		pred = vapply(seq_along(fits),function(i){
			ans = fits[[i]]$ans
			p = ans$prm
			f = target$evaluate(p)
			stopifnot(length(f$est)==j,is.finite(f$est[j]),f$est[j]>=0)
			f$est[j]
		},numeric(1))
		win = which.min(loss)
		w = exp(-(loss-min(loss))); w = w/sum(w)
		rows[[length(rows)+1L]] = data.frame(region=region_name,
			model=unname(c(full="RMT",nb="NB",gm="GM")[model]),
			method=c("free","profile_weighted","full_period_fixed"),week=week,
			obs=target$y[j],pred=c(pred[win],sum(w*pred),pred[fixed]))
	}
	do.call(rbind,rows)
}

prediction_metrics = function(x){
	do.call(rbind,lapply(split(x,list(x$region,x$model,x$method),drop=TRUE),function(z){
		stopifnot(nrow(z)==16L,setequal(z$week,1:16))
		e = z$pred-z$obs; le = log1p(z$pred)-log1p(z$obs)
		data.frame(z[1,c("region","model","method")],n=16L,RMSE=sqrt(mean(e^2)),
				   MAE=mean(abs(e)),RMSLE=sqrt(mean(le^2)),logMAE=mean(abs(le)))
	}))
}

# Parametric NB1 bootstrap: one MLE start per grid.
# Retry once on the same simulated dataset if necessary.
fit_once = function(ctx,p,tau,rho){
	tryCatch({
		ans = ctx$optimize(p); q = ans$prm; e = ctx$evaluate(q)
		ok = isTRUE(q$tau==tau) && isTRUE(q$rho==rho) && ctx$valid(q,e) &&
			 isTRUE(abs(ans$var_eval-e$eval)<=1e-5)
		list(ok=ok,converged=ok&&isTRUE(ans$success),ans=ans,e=e)
	},error=function(e) list(ok=FALSE,converged=FALSE,error=conditionMessage(e)))
}

bootstrap_model = function(model,region_name,mle,population,wno_beg,wno_end,weekly_cases,
							stringency_index,absolute_humidity,infection_to_report,
							google_mobility,testing_policy){
	grid = mle_grid(model)
	fits = if(model=="gm") list(mle) else mle$best
	stopifnot(length(fits)==nrow(grid))
	context = function(y) mle_context(model,population,y,stringency_index,
									 absolute_humidity,infection_to_report,
									 google_mobility,testing_policy)
	ctx = context(weekly_cases)
	best_index = which.min(vapply(fits,function(f) f$evals$eval,numeric(1)))
	b = fits[[best_index]]
	starts = lapply(fits,function(f) f$ans$prm)
	corrected = lapply(starts,interior_start,model=model,z3=ctx$z3)
	stopifnot(all(!vapply(corrected,is.null,logical(1))))
	mu = b$evals$est; r = b$ans$prm$r; pos = mu>0
	stopifnot(all(is.finite(mu)),all(mu>=0),is.finite(r),r>0,
			  all(is.finite(mu[pos]*r)),all(mu[pos]*r>0))
	j = match(region_name,c("England","Florida","HongKong","NewYork","Qatar","Tokyo","Victoria"))
	k = match(model,c("full","nb","gm"))
	RNGkind("Mersenne-Twister","Inversion","Rejection")
	boot = vector("list",10000L)
	for(id in 1:10000){
		set.seed(20261221L+((j-1L)*3L+k-1L)*10001L+id)
		y = numeric(length(mu))
		if(any(pos)) y[pos] = rnbinom(sum(pos),size=mu[pos]*r,mu=mu[pos])
		stopifnot(all(is.finite(y)),all(y>=0),all(y==floor(y)))
		ctx = context(y)
		unresolved = integer(); better_nonconv = Inf; best = NULL; bestnll = Inf
		for(i in seq_len(nrow(grid))){
			tau = grid$tau[i]; rho = grid$rho[i]
			f = fit_once(ctx,corrected[[i]],tau,rho)
			if(!f$converged){
				if(f$ok) better_nonconv = min(better_nonconv,f$e$eval)
				q = if(f$ok) f$ans$prm else starts[[best_index]]
				q$tau = tau; q$rho = rho
				q = interior_start(q,model,ctx$z3)
				f = if(is.null(q)) list(ok=FALSE,converged=FALSE) else fit_once(ctx,q,tau,rho)
				if(f$ok && !f$converged) better_nonconv = min(better_nonconv,f$e$eval)
			}
			if(!f$converged){unresolved = c(unresolved,i); next}
			if(f$e$eval<bestnll){bestnll = f$e$eval; best = f}
		}
		if(length(unresolved)||is.null(best)||better_nonconv<bestnll-1e-5)
			stop("Bootstrap review: ",region_name," ",model," replicate ",id)
		estimation = as.data.frame(matrix(best$e$est,nrow=1L))
		names(estimation) = sprintf("wno%d",wno_beg:(wno_end-1L))
		boot[[id]] = cbind(data.frame(eval=best$e$eval),as.data.frame(best$ans$prm),estimation)
	}
	do.call(rbind,boot)
}

save_plot = function (plotexpr, filename, width = 4, height = 3, ppi = 300, ...) {
	ext = tools::file_ext(filename)
	if (ext == "png") {
		png(filename, width = width, height = height, units = "in", 
			res = ppi)
		par(...)
		eval(plotexpr)
		dev.off()
	}else if (ext == "pdf") {
		pdf(filename, width = width, height = height)
		par(...)
		eval(plotexpr)
		dev.off()
	}else if (ext == "eps") {
		par(...)
		eval(plotexpr)
		dev.copy2eps(filename, width = width, height = height)
		dev.off()
	}
	else {
		warning(sprintf("fail to finde plot mode \"%s\" in save_plot", 
						ext))
	}
	return(plotexpr)
}
