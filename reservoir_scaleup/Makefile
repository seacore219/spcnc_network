# reservoir_scaleup reproduction. Inside the image the working directory is the repo; on a host, see README.
IMAGE ?= reservoir_scaleup
ARCH := $(shell uname -m)
JL := julia --project=.
# run as the calling user, so files written into the checkout stay theirs
DOCKER_RUN = docker run --rm --user $$(id -u):$$(id -g) -e HOME=/tmp -v $(CURDIR):/opt/rs -w /opt/rs

.PHONY: test smoke bench sweep image sif docker-test docker-smoke

test:               ## tier 1 (CPU, minutes): nTron toy validation, criticality smoke run, CriticalityMetrics tests, compare
	$(JL) -t 4 ntron_toy_validation/ntron_toy_validation.jl 5
	$(JL) -t 4 criticality/smoke.jl
	$(JL) -e 'using Pkg; Pkg.test("CriticalityMetrics")'
	$(JL) scripts/compare.jl results/test/$(ARCH) results/test/expected

smoke:              ## tier 2 (1 NVIDIA GPU): CPU/GPU parity of a random nTron reservoir
	$(JL) -t 4 scripts/gpu_smoke.jl

bench:              ## CPU vs GPU step time at N = 1e4, 1e5
	$(JL) -t 16 benchmarks/scaling.jl

sweep:              ## tier 3 (CPU, ~1 h at -P 4): the input-margin criticality sweep, then its summary
	scripts/run_jobs.sh -P 4 jobs/criticality.txt
	$(JL) criticality/summarize.jl

image:              ## build the Docker image (needs the submodules: git submodule update --init)
	docker build -f docker/Dockerfile -t $(IMAGE) .

sif: image          ## Apptainer image for HPC hosts
	docker save $(IMAGE) -o $(IMAGE).tar && apptainer build $(IMAGE).sif docker/apptainer.def

docker-test:
	$(DOCKER_RUN) $(IMAGE) make test

docker-smoke:
	$(DOCKER_RUN) --gpus all $(IMAGE) make smoke
