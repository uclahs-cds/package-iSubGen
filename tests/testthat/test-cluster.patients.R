test_that('cluster.patients handles data matrices with missing values', {
	set.seed(17);
	data.mat <- rbind(
		matrix(rnorm(15, mean = -2), nrow = 3, ncol = 5),
		matrix(rnorm(15, mean = 2), nrow = 3, ncol = 5),
		matrix(rnorm(15, mean = 0), nrow = 3, ncol = 5),
		matrix(rnorm(15, mean = 5), nrow = 3, ncol = 5)
		);
	rownames(data.mat) <- paste0('patient', 1:12);
	colnames(data.mat) <- paste0('feature', 1:5);
	data.mat[1, 1] <- NA;
	data.mat[2, ] <- NA;

	out.dir <- tempfile('iSubGen_test_');
	dir.create(out.dir);
	on.exit(unlink(out.dir, recursive = TRUE), add = TRUE);

	result <- cluster.patients(
		data.matrix = data.mat,
		distance.metric = 'euclidean',
		parent.output.dir = out.dir,
		new.result.dir = 'missing_patients_clustering',
		max.num.subtypes = 3,
		clustering.reps = 5,
		consensus.cluster.write.table = FALSE
		);

	expect_type(result, 'list');
	expect_named(result, c('clustering_result', 'subtype_table'));
	expect_s3_class(result$subtype_table, 'data.frame');
	expect_equal(nrow(result$subtype_table), nrow(data.mat));
	expect_equal(colnames(result$subtype_table), c('num_subtypes_2', 'num_subtypes_3'));
	expect_equal(rownames(result$subtype_table), rownames(data.mat));
	expect_false(any(is.na(result$subtype_table)));
	});

test_that('cluster.patients handles complete data matrices without missing values', {
	set.seed(17);
	data.mat <- rbind(
		matrix(rnorm(15, mean = -2), nrow = 3, ncol = 5),
		matrix(rnorm(15, mean = 2), nrow = 3, ncol = 5),
		matrix(rnorm(15, mean = 0), nrow = 3, ncol = 5),
		matrix(rnorm(15, mean = 5), nrow = 3, ncol = 5)
		);
	rownames(data.mat) <- paste0('patient', 1:12);
	colnames(data.mat) <- paste0('feature', 1:5);

	out.dir <- tempfile('iSubGen_test_complete_');
	dir.create(out.dir);
	on.exit(unlink(out.dir, recursive = TRUE), add = TRUE);

	result <- cluster.patients(
		data.matrix = data.mat,
		distance.metric = 'euclidean',
		parent.output.dir = out.dir,
		new.result.dir = 'complete_patients_clustering',
		max.num.subtypes = 3,
		clustering.reps = 5,
		consensus.cluster.write.table = FALSE
		);

	expect_s3_class(result$subtype_table, 'data.frame');
	expect_equal(nrow(result$subtype_table), nrow(data.mat));
	expect_equal(colnames(result$subtype_table), c('num_subtypes_2', 'num_subtypes_3'));
	expect_false(any(is.na(result$subtype_table)));
	});

test_that('dianaWithMissingPatients excludes missing patients and clusters remaining ones', {
	mat <- rbind(
		c(0, 0, 0),
		c(0.1, 0.1, 0.1),
		c(NA, NA, NA),
		c(10, 10, 10),
		c(10.1, 10.1, 10.1)
		);
	dist.obj <- dist(mat);

	assignments <- dianaWithMissingPatients(dist.obj, k = 2);
	expect_length(assignments, 5);
	expect_true(is.na(assignments[3]));
	expect_equal(assignments[1], assignments[2]);
	expect_equal(assignments[4], assignments[5]);
	expect_false(assignments[1] == assignments[4]);

	too.few <- dianaWithMissingPatients(dist.obj, k = 5);
	expect_true(all(is.na(too.few)));
	});
