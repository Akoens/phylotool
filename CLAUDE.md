# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project state

`phylotool` is currently the unmodified skeleton from `gradle init` (Java application). The base package is `nl.afkoens.phylotool`; the only code is the placeholder `App` / `AppTest`. When real code is added, the `application.mainClass` setting in `app/build.gradle.kts` may need to change, and this file should be updated to describe the actual architecture.

## Build setup

- Gradle 9.7.1 via the wrapper (`./gradlew`), Kotlin DSL build scripts.
- Single subproject `app` (included from `settings.gradle.kts`); all source lives under `app/src/{main,test}/java`.
- Java 21 toolchain; the foojay resolver plugin auto-downloads a JDK if none is installed.
- Dependency versions are managed in the version catalog `gradle/libs.versions.toml` and referenced as `libs.<name>` — add new dependencies there rather than hard-coding versions in `build.gradle.kts`.
- Current dependencies: Guava (implementation), JUnit Jupiter 6 (tests, JUnit Platform).
- Configuration cache is enabled (`gradle.properties`), so custom build logic must be configuration-cache compatible.
- No linter or formatter is configured.

## Commands

```bash
./gradlew build                       # compile + run tests
./gradlew run --args="..."            # run the application (application plugin)
./gradlew test                        # all tests
./gradlew test --tests 'nl.afkoens.phylotool.AppTest'                    # single test class
./gradlew test --tests 'nl.afkoens.phylotool.AppTest.appHasAGreeting'    # single test method
./gradlew installDist                 # runnable distribution in app/build/install/app
```
