dianaWithMissingPatients <- function(dist, k) {
	num.patients <- nrow(as.matrix(dist));
	assignment <- rep(NA, num.patients);
	missing.patient <- apply(is.na(as.matrix(dist)), 1, sum) == (num.patients - 1);
	missing.idx <- (num.patients - 1);
	while (any(is.na(as.matrix(dist)[!missing.patient, !missing.patient]))) {
		missing.patient <- apply(is.na(as.matrix(dist)), 1, sum) >= missing.idx;
		missing.idx <- missing.idx - 1;
		}
	if (sum(!missing.patient) >= 2) {
		clusters <- diana(as.dist(as.matrix(dist)[!missing.patient, !missing.patient]));
		if (sum(!missing.patient) >= k) {
			assignment[!missing.patient] <- cutree(clusters, k);
			}
		}
	return(assignment);
	}
