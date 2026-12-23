# 검토 완료 기록

현재 이 폴더에 승인된 대규모 또는 실험 대조 결과는 없다.

각 비교를 별도 JSON 파일로 보관하고 ../status.json에서 해당 모듈의 scale 또는 experiment에 상대 경로를 연결한다. 한 시험으로 두 단계를 동시에 올리지 않는다. 파일에는 case, kind, scope, reviewer, date, reference, observable, criterion, measured_error, limitations, source_sha256 및 decision을 명시한다. source_sha256은 시험한 코드 전체의 해시 맵이다. decision은 검토자 승인 후에만 accepted로 기록한다.

측정 위치, 조건, 기준 단위, 오차, 반복 수와 불확도를 보고서에 남기고 reference에서 참조한다. 입력과 측정 데이터의 재배포 권한을 확인한다. 도구는 형식과 소스 일치만 확인하며 근거의 과학적 타당성은 별도로 검토한다.
